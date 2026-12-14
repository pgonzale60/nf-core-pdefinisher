import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import score_end_ledger as sel

FIX = Path(__file__).resolve().parent / "fixtures" / "end_ledger"


def test_confusion_precision_recall_and_disagreements(tmp_path):
    res = sel.score(sel.read_ledger([FIX / "pred.end_ledger.tsv"]), sel.read_ledger([FIX / "truth.end_calls.tsv"]))
    c = res["confusion"]
    assert c[("CAP", "CAP")] == 3  # I 5p, I 3p (rdna_gap truth), II 5p (palindrome truth)
    assert c[("OPEN", "CAP")] == 1
    assert c[("SATELLITE_PORT", "OPEN")] == 1
    assert c[("CAP", "MISSING")] == 1  # IV 5p inverted_dup absent from prediction
    assert (res["tp"], res["pred_cap"], res["truth_cap"]) == (3, 4, 4)
    assert res["precision"] == 3 / 4 and res["recall"] == 3 / 4
    assert res["unscored_pred"] == 1  # V 5p
    reasons = {(d["chrom"], d["end"]): d["reason"] for d in res["disagreements"]}
    assert reasons == {
        ("II", "5p"): "structure_differs",
        ("II", "3p"): "overcall",
        ("III", "3p"): "call_differs",
        ("IV", "5p"): "pred_missing",
    }


def test_cli_writes_tsv_and_markdown(tmp_path, capsys):
    prefix = tmp_path / "out"
    sel.main(["--pred", str(FIX / "pred.end_ledger.tsv"), "--truth", str(FIX / "truth.end_calls.tsv"),
              "--out-prefix", str(prefix)])
    with open(f"{prefix}.confusion.tsv") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["truth\\pred", "CAP", "PROVISIONAL", "OPEN", "SATELLITE_PORT", "MISSING"]
    assert rows[1] == ["CAP", "3", "0", "0", "0", "1"]
    md = Path(f"{prefix}.md").read_text()
    assert "CAP precision 0.750 (3/4), CAP recall 0.750 (3/4)" in md
