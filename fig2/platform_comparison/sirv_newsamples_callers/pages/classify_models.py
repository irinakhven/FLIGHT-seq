"""Classify a reported model against the SIRV truth (shared with the BD144 benchmark pages)."""
import evaluate_structures as ev

FUZZY = 5


def classify_model(pred, truths_on_contig, truth_introns):
    """0 exact(±50 ends) 1 chain ok, ends off 2 fragment 3 novel junction 4 other."""
    best, d5, d3 = "", None, None
    chain = [t for t in truths_on_contig if ev.chain_match(pred, t, FUZZY)]
    if chain:
        p5, p3 = ev.end_coords(pred)
        t = min(chain, key=lambda t: abs(p5 - ev.end_coords(t)[0]) + abs(p3 - ev.end_coords(t)[1]))
        t5, t3 = ev.end_coords(t)
        best, d5, d3 = t["id"], p5 - t5, p3 - t3
        if pred["strand"] == "-":
            d5, d3 = -d5, -d3
        return (0 if abs(d5) <= 50 and abs(d3) <= 50 else 1), best, d5, d3
    def known(i):
        return any(abs(i[0] - j[0]) <= FUZZY and abs(i[1] - j[1]) <= FUZZY for j in truth_introns)
    if any(not known(i) for i in pred["introns"]):
        return 3, best, d5, d3
    pi = pred["introns"]
    for t in truths_on_contig:
        if t["strand"] != pred["strand"]:
            continue
        ti = t["introns"]
        if not pi:
            if any(a - 5 <= pred["start"] and pred["end"] <= b + 5 for a, b in t["exons"]):
                return 2, t["id"], None, None
            continue
        for k in range(len(ti) - len(pi) + 1):
            if all(abs(pi[m][0] - ti[k + m][0]) <= FUZZY and abs(pi[m][1] - ti[k + m][1]) <= FUZZY for m in range(len(pi))):
                return 2, t["id"], None, None
    return 4, best, d5, d3
