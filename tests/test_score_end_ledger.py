import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import score_end_ledger as sel

FIX = Path(__file__).resolve().parent / "fixtures" / "end_ledger"


def test_each_answer_is_scored_apart_and_excluded_ends_are_never_right_or_wrong():
    res = sel.score(sel.read_ledger([FIX / "pred.end_ledger.tsv"]), sel.read_ledger([FIX / "truth.end_calls.tsv"]))
    c = res["counts"]
    assert c[("telomere", "accepted", "supported", "supported")] == 3
    assert c[("germline_end", "accepted", "supported", "undecided")] == 1
    assert c[("arm_link", "accepted", "linked", "linked")] == 2
    assert c[("arm_link", "accepted", "blocked/too_few", "blocked")] == 1
    assert c[("arm_link", "accepted", "conflicting", "missing")] == 1  # IV 5p absent from the ledger
    # II 3p was called CAP but excluded from scoring: its claim is listed, not scored
    assert c[("telomere", "excluded", "unknown", "supported")] == 1
    assert [x[:3] for x in res["claims_at_excluded"]] == [("S1", "II", "3p")]
    assert res["all_three"] == {"accepted": 1, "excluded": 1} and res["unreviewed"] == 1


def test_cli_writes_tsv_and_markdown(tmp_path):
    prefix = tmp_path / "out"
    sel.main(["--pred", str(FIX / "pred.end_ledger.tsv"), "--truth", str(FIX / "truth.end_calls.tsv"), "--out-prefix", str(prefix)])
    with open(f"{prefix}.scores.tsv") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["column", "group", "expected", "predicted", "ends"]
    assert ["telomere", "accepted", "supported", "supported", "3"] in rows
    assert "1 of 4 accepted ends, 1 of 2 excluded ends" in Path(f"{prefix}.md").read_text()
