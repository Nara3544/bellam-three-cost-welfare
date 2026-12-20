from stream_certificate import remaining_indices, subset_status
from itertools import product

indices = remaining_indices()
assert len(indices)==238
assert set(indices)=={c for c in product(range(7),range(6),range(5),range(4))
                      if c[0]>=5 and c[1:]!=(5,4,3)}
records=[dict(control=c,status="PASS",full_cube_pass_contribution=True) for c in indices]
assert subset_status(records)=="PASS_SUBSET"
assert subset_status(records[:-1])=="PARTIAL"
assert subset_status(records+[records[0]])=="ERROR"
records[-1]["status"]="UNDECIDED"
assert subset_status(records)=="UNDECIDED"
print("PASS 238 subset accounting")
