"""Summarize a four-person Helios usability pilot locally. Requires only Python 3."""

import argparse
import csv
from decimal import Decimal, InvalidOperation
from statistics import median


HEADER = (
    "participant,period,method,task,setup_s,record_s,interpret_s,finished,helped,"
    "order_ok,unknown_ok,counts_ok,top3_ok,first_rank_ok,verdict_ok,early_exposure,"
    "restart_ok,first_problem"
).split(",")

# Each pair lists the assigned method and task in periods 1 and 2.
DESIGN = {
    "P1": (("usual", "A"), ("Helios", "B")),
    "P2": (("Helios", "B"), ("usual", "A")),
    "P3": (("usual", "B"), ("Helios", "A")),
    "P4": (("Helios", "A"), ("usual", "B")),
}
INDEPENDENT = {"finished": "yes", "helped": "no"}
SUCCESS = dict(INDEPENDENT, early_exposure="no")
SUCCESS.update({name: "yes" for name in HEADER if name.endswith("_ok") and name != "restart_ok"})


def load_rows(path):
    rows = {}
    with open(path, newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source, strict=True)
        if reader.fieldnames != HEADER:
            raise ValueError("Expected the original observations.csv column names and order.")
        for row in reader:
            where = "Line {}".format(reader.line_num)
            if None in row or None in row.values():
                raise ValueError(where + " has the wrong number of columns.")
            if not any(cell.strip() for cell in row.values()):
                continue
            # Ignore free text. The report uses only fixed participant codes and structured data.
            row.pop("first_problem")
            row = {key: value.strip() for key, value in row.items()}
            person, period = row["participant"], row["period"]
            if person not in DESIGN or period not in ("1", "2"):
                raise ValueError(where + " needs P1 through P4 and period 1 or 2.")
            if (row["method"], row["task"]) != DESIGN[person][int(period) - 1]:
                raise ValueError(where + " does not match the assigned method and task.")
            key = (person, row["method"])
            if key in rows:
                raise ValueError(where + " duplicates an assigned observation.")
            for field in list(SUCCESS) + ["restart_ok"]:
                row[field] = row[field].lower()
                if row[field] not in ("yes", "no", ""):
                    raise ValueError(where + " needs yes, no or a blank in " + field + ".")
            for field in ("setup_s", "record_s", "interpret_s"):
                raw = row[field]
                if not raw:
                    row[field] = None
                    continue
                try:
                    seconds = Decimal(raw)
                except InvalidOperation:
                    seconds = None
                if seconds is None or not seconds.is_finite() or seconds < 0:
                    raise ValueError(where + " needs nonnegative seconds in " + field + ".")
                row[field] = seconds
            rows[key] = row
    return rows


def status(row, criteria):
    """A known failure takes precedence over incomplete information."""
    pending = False
    for field, expected in criteria.items():
        if not row.get(field):
            pending = True
        elif row[field] != expected:
            return "failed"
    return "pending" if pending else "successful"


def elapsed(row):
    if status(row, SUCCESS) != "successful":
        return None
    if row["record_s"] is None or row["interpret_s"] is None:
        return None
    return row["record_s"] + row["interpret_s"]


def summarize(rows):
    print("Helios usability pilot | 4 planned participants")
    for method in ("Helios", "usual"):
        assigned = [rows.get((person, method), {}) for person in DESIGN]
        results = [status(row, SUCCESS) for row in assigned]
        independent = sum(status(row, INDEPENDENT) == "successful" for row in assigned)
        print("{} | {}/4 successful | {}/4 pending | {}/4 known failures | "
              "{}/4 independent completions".format(
                  method, results.count("successful"), results.count("pending"),
                  results.count("failed"), independent))

    print("Paired time in seconds | Helios minus usual | recording plus interpretation")
    differences = []
    for person in DESIGN:
        qhl = elapsed(rows.get((person, "Helios"), {}))
        usual = elapsed(rows.get((person, "usual"), {}))
        if qhl is not None and usual is not None:
            difference = qhl - usual
            differences.append(difference)
            print("{} | {:+f} s".format(person, difference))
    print("{} complete successful pairs with times | {} excluded or pending".format(
        len(differences), len(DESIGN) - len(differences)))
    if differences:
        print("Median paired difference | {:+f} s".format(median(differences)))
    else:
        print("Median unavailable until a successful pair has both times.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_path", metavar="observations.csv")
    args = parser.parse_args()
    try:
        summarize(load_rows(args.csv_path))
    except OSError:
        parser.error("Could not read the observations file.")
    except (ValueError, csv.Error, ArithmeticError) as exc:
        parser.error(str(exc))
