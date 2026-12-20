# Standalone preparation of plotting coordinates. Run from this folder with
# Rscript --vanilla map_prepare.R. No network access or graphics device.
.libPaths(c(normalizePath('rlib', mustWork=FALSE),.libPaths()))
suppressPackageStartupMessages(library(maps))
suppressPackageStartupMessages(library(sf))
dpath <- "data"
study <- lapply(1L, function(i) {
  tab <- read.csv(file.path(dpath,paste0(i,"Country.csv")),encoding="UTF-8",
                  stringsAsFactors=FALSE, check.names=FALSE)
  stopifnot(!anyDuplicated(tab$iso3),all(grepl("^[A-Z]{3}$",tab$iso3)))
  setNames(as.character(tab[[1]]),tab$iso3)
})

# Native maps clipping inserts vertices at the date line and separates parts.
m <- maps::map("world",fill=TRUE,plot=FALSE,wrap=c(-180,180))
present <- is.finite(m$x) & is.finite(m$y)
idx <- unname(split(which(present),cumsum(!present)[present]))
stopifnot(length(idx)==length(m$names))
keep <- !grepl("^Antarctica(:|$)",m$names)
idx <- idx[keep]
nm <- m$names[keep]

# Match a complete name or hierarchy level. More specific names take precedence
# (Hong Kong, Macao, Aland, Svalbard). Prefix-only matching would merge Nigeria
# into Niger, Dominican Republic into Dominica and Guinea-Bissau into Guinea.
lookup <- maps::iso3166
code <- rep(NA_character_,length(nm))
for (i in order(nchar(lookup$mapname))) {
  take <- grepl(paste0("^",lookup$mapname[i],"(:|$)"),nm,perl=TRUE)
  code[take] <- lookup$a3[i]
}
code[!grepl("^[A-Z]{3}$",code)] <- NA_character_
check <- c("Nigeria"="NGA","Niger"="NER","Dominican Republic"="DOM",
           "Guinea-Bissau"="GNB","Guinea"="GIN","China:Hong Kong"="HKG",
           "China:Macao"="MAC","China"="CHN","French Guiana"="GUF")
stopifnot(all(code[match(names(check),nm)]==check),!any(code=="ATA",na.rm=TRUE))
stopifnot(all(vapply(idx,function(q) m$x[q[1]]==m$x[tail(q,1)] &&
                                    m$y[q[1]]==m$y[tail(q,1)],logical(1))))
nr <- length(idx)
p <- unlist(lapply(idx,function(q)head(q,-1)),use.names=FALSE)
x <- m$x[p]
y <- m$y[p]
ring <- rep(seq_len(nr),lengths(idx)-1L)
id <- as.integer(factor(paste(x,y)))
original <- seq_along(x)
make_geom <- function(active) {
  rings <- split(active,ring[active])
  st_sfc(unname(lapply(rings,function(ii) {
    k <- c(ii,ii[1L])
    st_polygon(list(cbind(x[k],y[k])))
  })))
}
input_shapes <- make_geom(original)
stopifnot(length(input_shapes)==nr,all(st_is_valid(input_shapes)))
area0 <- as.numeric(st_area(input_shapes))
intersections <- function(shapes) {
  ov <- st_overlaps(shapes)
  a <- rep(seq_along(ov),lengths(ov))
  b <- unlist(ov,use.names=FALSE)
  keep <- a<b
  a[keep]+nr*b[keep]
}
existing_overlaps <- intersections(input_shapes)

# Thin rings jointly. Opposite sides of a shared arc have identical vertex IDs.
# Remove only nonadjacent vertices with the least local displacement. Protect
# junctions, date-line vertices and the outlines of small islands. On a failed
# ring check the original geometry and shared vertices of that ring are locked.
thin <- function(frozen, budget=59500L) {
  k <- original
  for (pass in 1:20) {
    excess <- length(k)+nr-budget
    if (excess<=0L) break
    r <- ring[k]
    n <- tabulate(r,nbins=nr)
    end <- cumsum(n)
    start <- end-n+1L
    pos <- seq_along(k)
    ip <- pos-1L
    ip[start] <- end
    iq <- pos+1L
    iq[end] <- start
    v <- id[k]
    a <- k[ip]
    b <- k[iq]
    u <- pmin(id[a],id[b])
    w <- pmax(id[a],id[b])
    first <- match(v,v)
    locked <- r %in% frozen | n[r]<=10L | abs(x[k])>179.99999 |
              u!=u[first] | w!=w[first] | u==w
    locked <- v %in% v[locked]
    dx <- x[b]-x[a]
    dy <- y[b]-y[a]
    t <- pmin(1,pmax(0,((x[k]-x[a])*dx+(y[k]-y[a])*dy)/pmax(1e-20,dx^2+dy^2)))
    delta <- (x[k]-x[a]-t*dx)^2 + (y[k]-y[a]-t*dy)^2
    score <- delta[first]
    score[locked] <- Inf
    better <- function(j) score<score[j] | (score==score[j] & v<v[j])
    cand <- which(!locked & pos==first & better(ip) & better(iq))
    if (!length(cand)) stop("Cannot reduce without losing protected geometry.")
    cand <- cand[order(score[cand],v[cand])]
    nremove <- cumsum(tabulate(first,nbins=length(k))[cand])
    take <- seq_len(which(nremove>=min(excess,10000L,max(nremove)))[1])
    k <- k[!v %in% v[cand[take]]]
  }
  k
}
frozen <- integer(0)
for (retry in 1:12) {
  active <- thin(frozen)
  g <- make_geom(active)
  bad <- which(!st_is_valid(g) | abs(as.numeric(st_area(g))/area0-1)>0.06)
  if (!length(bad)) {
    new <- setdiff(intersections(g),existing_overlaps)
    bad <- unique(c((new-1L)%%nr+1L,(new-1L)%/%nr))
  }
  if (!length(bad)) break
  frozen <- union(frozen,bad)
}
stopifnot(!length(bad),length(g)==nr,all(st_is_valid(g)),
          all(as.numeric(st_area(g))>0),length(active)+nr<=60000L)
# Largest first allows smaller enclaves to overlay their surrounding polygons.
ord <- order(as.numeric(st_area(g)),decreasing=TRUE)
all_rings <- unname(split(active,ring[active]))
world <- lapply(ord,function(i) {
  ii <- all_rings[[i]]
  ii <- c(ii,ii[1])
  list(x=x[ii],y=y[ii],iso3=code[i])
})
stopifnot(all(vapply(world,function(z) {
  is.character(z$iso3) && length(z$iso3)==1L && length(z$x)==length(z$y) &&
  length(z$x)>=4L && all(is.finite(z$x)) && all(is.finite(z$y)) &&
  all(abs(z$x)<=180) && all(abs(z$y)<=90) && all(abs(diff(z$x))<=180)
}, logical(1))))

# A code-level audit with both unmatched data rows and background-only shapes.
allcodes <- sort(unique(c(code,unlist(lapply(study,names)))))
legend <- vapply(allcodes,function(cc) {
  labels <- vapply(study,function(v) unname(v[cc]),character(1))
  labels <- c(labels,lookup$ISOname[lookup$a3==cc])
  labels[!is.na(labels)][1L]
},character(1))
cnt <- tabulate(match(code,allcodes),nbins=length(allcodes))
avail <- sapply(study,function(v)allcodes %in% names(v))
summary_table <- data.frame(iso3=allcodes,location=unname(legend),polygons=cnt,
              study_1=avail[,1],
              status=ifelse(cnt==0,"missing_geometry",
                        ifelse(rowSums(avail)==0,"basemap_only","matched")),
              notes=ifelse(cnt==0,"No polygon in maps world. Retain data in tables.",
                   ifelse(rowSums(avail)==0,"No country estimate. Use neutral fill.",
                          "Match by ISO3 for each available study.")),stringsAsFactors=FALSE)
for (name in unique(nm[is.na(code)])) {
  summary_table <- rbind(summary_table,data.frame(iso3=NA_character_,location=name,
      polygons=sum(nm==name),study_1=FALSE,
      status="unassigned_geometry",notes="No ISO3 mapping in local reference. Use neutral fill."))
}
saveRDS(world,file.path(dpath,"world.rds"),version=3)
write.csv(summary_table,file.path(dpath,"map_coverage.csv"),row.names=FALSE,
          fileEncoding="UTF-8",na="")
cat(sprintf("maps %s. %i polygons. %i -> %i vertices. %i locked polygons.\n",
            packageVersion("maps"),nr,length(p)+nr,length(active)+nr,length(frozen)))
for(i in 1L)cat(sprintf("Study %i: %i of %i. Missing: %s\n",1L,
    sum(avail[,i] & cnt>0),sum(avail[,i]),paste(allcodes[avail[,i] & !cnt],collapse=" ")))
print(summary_table[summary_table$status %in% c("unassigned_geometry","missing_geometry"),])

