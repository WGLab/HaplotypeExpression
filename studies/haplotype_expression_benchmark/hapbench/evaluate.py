"""Matched log-scale Figure 1 pilot with crossed donor/gene bootstrap.

This estimates pooled concordance, not per-gene heritability or kappa.
Gene centering is recomputed within each bootstrap draw.
"""
import math
import random
from collections import Counter, defaultdict
from html import escape

from .tables import new_output, number, provenance, read_table, unique, write_table


def correlation(x, y, weights):
    total = sum(weights)
    if total <= 0:
        return None
    mx = sum(w * a for w, a in zip(weights, x)) / total
    my = sum(w * b for w, b in zip(weights, y)) / total
    vx = sum(w * (a - mx) ** 2 for w, a in zip(weights, x))
    vy = sum(w * (b - my) ** 2 for w, b in zip(weights, y))
    if vx <= 0 or vy <= 0:
        return None
    cov = sum(w * (a - mx) * (b - my) for w, a, b in zip(weights, x, y))
    return max(-1.0, min(1.0, cov / math.sqrt(vx * vy)))


def centered(values, genes, weights):
    sums, mass = defaultdict(float), defaultdict(float)
    for v, g, w in zip(values, genes, weights):
        sums[g] += v * w
        mass[g] += w
    return [v - sums[g] / mass[g] if mass[g] else 0.0 for v, g in zip(values, genes)]


def metrics(rows, weights):
    genes = [r["gene_id"] for r in rows]
    a = centered([r["obs_A"] for r in rows], genes, weights)
    ah = centered([r["pred_A"] for r in rows], genes, weights)
    d, dh = [r["obs_D"] for r in rows], [r["pred_D"] for r in rows]
    ra, rd = correlation(ah, a, weights), correlation(dh, d, weights)
    dc = correlation(centered(dh, genes, weights), centered(d, genes, weights), weights)
    nonzero = [(w, x * y > 0) for w, x, y in zip(weights, dh, d) if x != 0 and y != 0]
    denom = sum(w for w, _ in nonzero)
    return {"r_A": ra, "r_D": rd, "r_D_centered": dc,
            "gap": rd - ra if ra is not None and rd is not None else None,
            "direction_concordance": sum(w * same for w, same in nonzero) / denom if denom else None}


def quantile(values, p):
    values = sorted(values)
    at = (len(values) - 1) * p
    lo, hi = math.floor(at), math.ceil(at)
    return values[lo] + (at - lo) * (values[hi] - values[lo])


def bootstrap(rows, n, seed):
    rng = random.Random(seed)
    donors = sorted({r["donor_id"] for r in rows})
    genes = sorted({r["gene_id"] for r in rows})
    draws = defaultdict(list)
    for _ in range(n):
        dw = Counter(rng.choices(donors, k=len(donors)))
        gw = Counter(rng.choices(genes, k=len(genes)))
        # Product weights preserve the crossed dependence structure.
        weights = [dw[r["donor_id"]] * gw[r["gene_id"]] for r in rows]
        for key, value in metrics(rows, weights).items():
            if value is not None:
                draws[key].append(value)
    return draws


def figure(path, results):
    height = 100 + 45 * len(results)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="{height}" viewBox="0 0 1000 {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<text x="20" y="25" font-family="sans-serif" font-size="17">Pilot: average (blue) vs allelic contrast (orange)</text>']
    def xpos(value):
        return 650 + 290 * value
    for tick in (-1, -0.5, 0, 0.5, 1):
        x = xpos(tick)
        out.append(f'<line x1="{x}" x2="{x}" y1="48" y2="{height-25}" stroke="#ddd"/>')
        out.append(f'<text x="{x}" y="45" text-anchor="middle" font-family="sans-serif" font-size="11">{tick}</text>')
    for i, row in enumerate(results):
        y = 75 + 45 * i
        label = escape(f"{row['tissue']} / {row['model']} ({row['n_donors']} donors)")
        out.append(f'<text x="15" y="{y}" font-family="sans-serif" font-size="11">{label}</text>')
        for key, color, dy in (("r_A", "#2171b5", -5), ("r_D", "#d95f02", 6)):
            if row[key] is None:
                continue
            lo, hi = row[key + "_lo"], row[key + "_hi"]
            if lo is not None and hi is not None:
                out.append(f'<line x1="{xpos(lo)}" x2="{xpos(hi)}" y1="{y+dy}" y2="{y+dy}" stroke="{color}"/>')
            out.append(f'<circle cx="{xpos(row[key])}" cy="{y+dy}" r="4" fill="{color}"/>')
    out.append('</svg>')
    path.write_text("\n".join(out) + "\n")


def evaluate(labels_path, predictions_path, totals_path, output, *, min_donors=3,
             min_gene_donors=3, resamples=1000, seed=20261011, prediction_epsilon=1e-6):
    if min_donors < 3 or min_gene_donors < 2 or resamples < 20:
        raise ValueError("require min_donors>=3, min_gene_donors>=2 and resamples>=20")
    if number(prediction_epsilon, "prediction_epsilon", 0) == 0:
        raise ValueError("prediction_epsilon must be positive")
    labels = unique(read_table(labels_path, ("sample_id", "donor_id", "tissue", "gene_id", "eligible")),
                    ("sample_id", "gene_id"), "labels")
    unique(labels.values(), ("donor_id", "tissue", "gene_id"), "labels")
    for row in labels.values():
        if row["eligible"] not in ("0", "1"):
            raise ValueError("eligible must be 0 or 1")
    labels = {k: r for k, r in labels.items() if r["eligible"] == "1"}
    totals = unique(read_table(totals_path, ("sample_id", "gene_id", "total_expression", "normalization")),
                    ("sample_id", "gene_id"), "total expression")
    normalizations = {r["normalization"] for r in totals.values()}
    if len(normalizations) != 1:
        raise ValueError("use one documented total-expression normalization per evaluation")
    predictions = unique(read_table(predictions_path,
                         ("sample_id", "gene_id", "model", "track_id", "modality", "prediction_H1", "prediction_H2")),
                         ("sample_id", "gene_id", "model"), "predictions")
    models = sorted({r["model"] for r in predictions.values()})
    if not models:
        raise ValueError("no predictions")
    by_model = {model: {} for model in models}
    for row in predictions.values():
        # Validate even unmatched rows; NaN must never turn into silent attrition.
        number(row["prediction_H1"], "prediction_H1", 0)
        number(row["prediction_H2"], "prediction_H2", 0)
        by_model[row["model"]][row["sample_id"], row["gene_id"]] = row
    for row in totals.values():
        number(row["total_expression"], "total_expression")
    # All models in this invocation share the exact same rows.
    common = set(labels) & set(totals)
    for model in models:
        common &= set(by_model[model])
    if not common:
        raise ValueError("no common eligible label/total/prediction keys")
    groups = defaultdict(list)
    for key in sorted(common):
        groups[labels[key]["tissue"]].append(key)
    out = new_output(output)
    results, matched, attrition = [], [], []
    for tissue in sorted({r["tissue"] for r in labels.values()}):
        keys = groups[tissue]
        gene_donors = defaultdict(set)
        for k in keys:
            gene_donors[k[1]].add(labels[k]["donor_id"])
        retained = [k for k in keys if len(gene_donors[k[1]]) >= min_gene_donors]
        nd = len({labels[k]["donor_id"] for k in retained})
        ng = len({k[1] for k in retained})
        reason = "" if nd >= min_donors and ng >= 2 else "insufficient_donors_or_genes"
        tissue_labels = {k for k, r in labels.items() if r["tissue"] == tissue}
        for model in models:
            attrition.append({"tissue": tissue, "model": model, "eligible_labels": len(tissue_labels),
                              "missing_total": len(tissue_labels - set(totals)),
                              "missing_prediction": len(tissue_labels - set(by_model[model])),
                              "all_model_common": len(keys), "after_gene_donor_filter": len(retained),
                              "n_donors": nd, "status": reason or "evaluated"})
        if reason:
            continue
        for model in models:
            tracks = {(by_model[model][k]["track_id"], by_model[model][k]["modality"]) for k in retained}
            if len(tracks) != 1:
                raise ValueError(f"{tissue}/{model}: multiple track/modality choices; predefine aggregation")
            track, modality = next(iter(tracks))
            rows = []
            for k in retained:
                label, pred = labels[k], by_model[model][k]
                h1, h2 = float(pred["prediction_H1"]), float(pred["prediction_H2"])
                rows.append({"sample_id": k[0], "gene_id": k[1], "donor_id": label["donor_id"],
                             "tissue": tissue, "model": model, "track_id": track, "modality": modality,
                             "obs_A": number(totals[k]["total_expression"], "total_expression"),
                             "obs_D": number(label["observed_log_ratio"], "observed_log_ratio"),
                             "pred_A": math.log1p(h1 / 2 + h2 / 2),
                             "pred_D": math.log(h1 + prediction_epsilon) - math.log(h2 + prediction_epsilon)})
            point = metrics(rows, [1] * len(rows))
            # Same seed and key order -> paired bootstrap weights across all models.
            draws = bootstrap(rows, resamples, seed)
            result = {"tissue": tissue, "model": model, "track_id": track, "modality": modality,
                      "n_rows": len(rows), "n_donors": nd, "n_genes": ng,
                      "normalization": next(iter(normalizations)), **point}
            for key in point:
                valid = draws[key]
                # Avoid reassuring intervals built from a tiny fraction of valid draws.
                enough = len(valid) >= math.ceil(0.8 * resamples)
                result[key + "_lo"] = quantile(valid, 0.025) if enough else None
                result[key + "_hi"] = quantile(valid, 0.975) if enough else None
                result[key + "_valid_bootstraps"] = len(valid)
            results.append(result)
            matched.extend(rows)
    write_table(out / "attrition.tsv", attrition)
    if results:
        write_table(out / "metrics.tsv", results)
        write_table(out / "matched_rows.tsv", matched)
        figure(out / "figure1_pilot.svg", results)
    config = {"min_donors": min_donors, "min_gene_donors": min_gene_donors,
              "resamples": resamples, "seed": seed, "prediction_epsilon": prediction_epsilon,
              "average": "gene-centered observed normalized log expression vs log1p predicted haplotype mean",
              "contrast": "uncentered log allelic ratio; gene-centered sensitivity also reported",
              "bootstrap": "crossed donor/gene multinomial product weights, recenter each draw",
              "matching": "intersection across every model in this invocation"}
    provenance(out, (labels_path, predictions_path, totals_path), config,
               {"common_keys": len(common), "evaluated_groups": len(results),
                "prediction_keys_without_eligible_labels": {m: len(set(by_model[m]) - set(labels)) for m in models},
                "status": "complete" if results else "no_evaluable_tissues"})
    return results
