import csv
from collections import Counter
from pathlib import Path
import json

rows = list(csv.DictReader(Path(__file__).with_name("fixture.csv").open()))
truth, assigned, outcomes = Counter(), Counter(), Counter()
for row in rows:
    n = int(row["count"])
    source = row["source"]
    allowed = set(row["allowed"].split("+"))
    predicted = set(row["prediction"].split("+"))
    assert n > 0 and source in allowed
    truth[source] += n
    if len(predicted) > 1:
        assert predicted == allowed
        outcomes["unresolved_set"] += n
    else:
        label = next(iter(predicted))
        assigned[label] += n
        outcomes["correct_unique" if label == source else "wrong_unique"] += n
total = truth.total()
labels = sorted(truth.keys() | assigned.keys())
receipt = dict(kind="fixture", denominator=total, detected=sorted(truth.keys() & assigned.keys()),
               missed=sorted(truth.keys()-assigned.keys()), added=sorted(assigned.keys()-truth.keys()),
               absolute_error_pp={k:100*abs(truth[k]-assigned[k])/total for k in labels},
               outcomes=dict(outcomes), algorithm_result="missing")
assert total == 8 and assigned.total()+outcomes["unresolved_set"] == total
assert receipt["detected"] == ["A"] and receipt["missed"] == ["B"] and receipt["added"] == ["C"]
assert receipt["absolute_error_pp"] == {"A":12.5,"B":50,"C":12.5}
assert outcomes == {"correct_unique":4,"wrong_unique":2,"unresolved_set":2}
print(json.dumps(receipt,indent=2))
