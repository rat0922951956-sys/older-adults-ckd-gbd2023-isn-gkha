"""Extract global GBD age-65+ histories and age-by-sex baseline estimates.

Usage: python history_extract.py PATH_TO_SOURCE_PROJECT
The source project is read-only. All outputs go to ./data beside this script.
history.csv uses GBD 2023 for all studies. ages.csv uses GLOBOCAN 2024 for
study 2 and GBD 2023 for studies 1 and 3. Counts retain unrounded estimates.
"""
import argparse
import csv
import math
from collections import defaultdict, Counter
from pathlib import Path
from statistics import median

AGES = ("65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95+")
WEIGHTS = dict(zip(AGES[:4] + ("85+",), (3000, 2000, 1000, 500, 500)))
SEXES = ("Both", "Male", "Female")
STAGED = {
    1: "GBD2023_增补_20261217_03/gbd2023_ckd_elderly.csv",
    2: "GBD2023_补充_20261217/gbd2023_kidney_cancer.csv",
    3: "GBD2023_增补_20261217_02/gbd2023_kidney_dysfunction_attr.csv",
}
SUPPLEMENTS = {
    1: "e13a5467 964eb837 96f79f30 8fddc988 de6aff4b f357e388",
    2: "",
    3: "cc226522 657d0790 daea95f8 1bd6796a d981b331",
}
CAUSES = {
    1: {
        "Chronic kidney disease": "All CKD",
        "Chronic kidney disease due to diabetes mellitus type 2": "T2DM nephropathy",
        "Chronic kidney disease due to diabetes mellitus type 1": "T1DM nephropathy",
        "Chronic kidney disease due to hypertension": "Hypertensive nephropathy",
        "Chronic kidney disease due to glomerulonephritis": "Glomerulonephritis",
        "Chronic kidney disease due to other and unspecified causes": "Other/unspecified CKD",
    },
    2: {"Kidney cancer": "Cancer"},
    3: {
        "All causes": "All causes",
        "Chronic kidney disease": "Direct CKD",
        "Cardiovascular diseases": "Attributable CVD",
        "Ischemic heart disease": "IHD",
        "Stroke": "Stroke",
        "Lower extremity peripheral arterial disease": "PAD",
        "Gout": "Gout",
        "Chronic kidney disease due to diabetes mellitus type 2": "T2DM CKD",
        "Chronic kidney disease due to diabetes mellitus type 1": "T1DM CKD",
        "Chronic kidney disease due to hypertension": "HTN CKD",
        "Chronic kidney disease due to glomerulonephritis": "GN CKD",
        "Chronic kidney disease due to other and unspecified causes": "Other CKD",
    },
}


def read(path):
    with path.open("r", newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f)


def global_rows(path):
    # The input extracts store each observation on one line. Check the exact
    # location field after filtering for the literal global location name.
    with path.open("r", newline="", encoding="utf-8-sig") as f:
        fields = next(csv.reader(f))
        yield from csv.DictReader((line for line in f if "Global" in line), fieldnames=fields)


def gbd(paper, folder):
    files = [folder / STAGED[paper]]
    for key in SUPPLEMENTS[paper].split():
        files.append(folder / "source_IHME_2023" / f"IHME-GBD_2023_DATA-{key}-1.csv")
    wide = defaultdict(dict)
    duplicate = 0
    for source in files:
        for row in global_rows(source):
            if row["stage_location" if paper == 2 else "location_name"] != "Global":
                continue
            year, sex = int(row["year"]), row["sex_name"]
            if not (1990 <= year <= 2023 and sex in SEXES and (year == 2023 or sex == "Both")):
                continue
            age = row["stage_age"] if paper == 2 else row["age_name"].removesuffix(" years")
            metric = row["metric_name"]
            if age not in AGES or metric not in ("Number", "Rate"):
                continue
            cause = CAUSES[paper][row["cause_name"]]
            measure = row["measure_name"].split(" (")[0]
            key = (year, sex, age, cause, measure)
            if metric in wide[key]:
                duplicate += 1
                continue
            wide[key][metric] = float(row["val"])

    # Recover a single denominator for each sex, year and original age group.
    pop_obs = defaultdict(list)
    for key, values in wide.items():
        if "Rate" in values and "Number" in values and values["Rate"] > 0:
            pop_obs[key[:3]].append(values["Number"] / values["Rate"] * 100000)
    pop = {k: median(v) for k, v in pop_obs.items()}
    pooled = defaultdict(dict)
    for (year, sex, age, cause, measure), values in wide.items():
        if "Number" not in values or (year, sex, age) not in pop:
            continue
        pooled[year, sex, cause, measure][age] = (values["Number"], pop[year, sex, age])
    print(f"Study {paper}: {duplicate} duplicate metrics removed; {len(pooled)} age profiles.")
    history, profiles = [], {}
    for (year, sex, cause, measure), groups in sorted(pooled.items()):
        if set(groups) != set(AGES):
            print("Incomplete profile excluded", paper, year, sex, cause, measure, set(AGES)-set(groups))
            continue
        bands = {}
        for band in WEIGHTS:
            members = (band,) if band != "85+" else AGES[4:]
            count = math.fsum(groups[x][0] for x in members)
            denominator = math.fsum(groups[x][1] for x in members)
            bands[band] = (count, 100000 * (count / denominator))
        if year == 2023:
            profiles[sex, cause, measure] = bands
        if sex == "Both":
            history.append((paper, year, cause, measure, *summary(bands)))
    return history, profiles


def summary(bands):
    if set(bands) != set(WEIGHTS):
        raise ValueError("A five-band age distribution is required")
    count = math.fsum(v[0] for v in bands.values())
    rate = math.fsum(bands[band][1] * w for band, w in WEIGHTS.items()) / sum(WEIGHTS.values())
    return count, rate


def globocan(folder):
    profiles = defaultdict(dict)
    for row in read(folder / "globocan2024_kidney_cancer.csv"):
        if row["location"] != "Global" or row["year"] != "2024":
            continue
        sex = row["sex"].removesuffix("s")
        measure = {"Mortality": "Deaths", "Incidence": "Incidence"}[row["measure"]]
        band = row["age_group"]
        key = (sex, "Cancer", measure)
        assert sex in SEXES and band in WEIGHTS and band not in profiles[key]
        count = int(row["cases"])
        profiles[key][band] = (count, 100000 * count / float(row["population"]))
    assert len(profiles) == 6
    return profiles


def validate(paper, tables, history, profiles):
    errors = defaultdict(list)

    def compare(key, calc, expected, rounded=False):
        value = float(expected)
        diff = abs(value - calc)
        if not math.isclose(calc, value, rel_tol=1e-10, abs_tol=0.005001 if rounded else 1e-8):
            raise ValueError((paper, key, calc, value))
        errors["rounded rates" if rounded else key].append(diff)

    hist = {(year, cause, measure): (count, rate) for _, year, cause, measure, count, rate in history}
    for row in read(next(tables.glob("Table_APC_2000_2023*.csv"))):
        if row["location_std"] != "Global" or row["sex"] != "Both" or row.get("period","2000-2023") != "2000-2023":
            continue
        for year in (2000, 2023):
            n, rate = hist[year, row.get("cause_short", "Cancer"), row["measure_std"]]
            compare("APC counts", n, row[f"total_cases_{year}"])
            compare("APC rates", rate, row[f"asr_65plus_{year}"])
    assert errors["APC counts"]

    if paper == 2:
        table = read(next(tables.glob("Table1_*.csv")))
        row = next(r for r in table if r["location"] == "Global")
        for (sex, _, measure), bands in profiles.items():
            n, rate = summary(bands)
            suffix, code = ("inc", "asir") if measure == "Incidence" else ("mor", "asmr")
            compare("baseline counts", n, row[f"cases_{suffix}_{sex}"])
            compare("baseline rates", rate, row[f"{code}_{sex}"], rounded=True)
    else:
        path = next(p for p in tables.glob("Table1_*.csv") if "with_95UI" not in p.name)
        index = {row["cause_short"]: row for row in read(path) if row.get("age_scope", "65+").startswith("65+")}
        prefix_n, prefix_r = ("total_cases", "asr_65plus") if paper == 1 else ("cases", "rate")
        for (sex, cause, measure), bands in profiles.items():
            row = index.get(cause, {})
            key = f"{measure}_{sex}"
            if f"{prefix_n}_{key}" not in row or row[f"{prefix_n}_{key}"] in ("", "NA"):
                continue  # Some source measures (e.g., YLLs) are absent from Table 1.
            n, rate = summary(bands)
            compare("baseline counts", n, row[f"{prefix_n}_{key}"])
            compare("baseline rates", rate, row[f"{prefix_r}_{key}"])
    assert errors["baseline counts"]
    print("Checks (n, max absolute deviation):", {k: (len(v),max(v)) for k,v in errors.items()})
    print("Series lengths:", Counter((row[2],row[3]) for row in history))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_root", type=Path)
    root = parser.parse_args().source_root.resolve(strict=True)
    output = Path(__file__).resolve().parent / "data"
    if output == root or output == root / "data":
        raise ValueError("Keep the extraction script outside the source project.")
    history, ages = [], []
    for paper in [1]:
        folder = root
        subset, profiles = gbd(paper, folder / "data")
        if paper == 2:
            profiles = globocan(folder / "data")
        validate(paper, folder / "outputs" / "tables", subset, profiles)
        history.extend(subset)
        for (sex, cause, measure), bands in sorted(profiles.items()):
            for age in WEIGHTS:
                ages.append((paper, age, sex, cause, measure, *bands[age]))
    output.mkdir(exist_ok=True)
    for name, header, rows in (
        ("history.csv", "paper year cause measure count rate", history),
        ("ages.csv", "paper age sex cause measure count rate", ages),
    ):
        with (output / name).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(header.split())
            writer.writerows(rows)
        print(f"Wrote {len(rows)} rows in {name}.")


if __name__ == "__main__":
    main()
