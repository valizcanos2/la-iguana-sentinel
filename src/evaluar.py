"""08 y 09. Comparación pareada con predicción fuera de bloque."""

import json
from functools import partial
import numpy as np
import pandas as pd
from preparar import check, save as guardar_csv
from rutas import EVAL
from scipy.spatial import cKDTree
from sklearn.metrics import confusion_matrix, f1_score, precision_recall_fscore_support
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits


def prueba(df, nombre, km=1, ano=2020, veg=False, out=EVAL):
    save = partial(guardar_csv, carpeta=out)
    cols = json.loads((out / "metadatos.json").read_text())["predictores"]
    pred = {"A": [f"NDVI_{ano}", f"NDMI_{ano}"], "B": cols[:10], "C": cols[:16]}
    valid = df[pred["A"] + pred["C"]].notna().all(axis=1)
    if veg:
        valid &= df.clase != "Tejido"
    d = df[valid].reset_index(drop=True).copy()
    check(d.objectid.is_unique and not d.duplicated(["x", "y"]).any(), "Duplicados")
    lab = np.sort(d.clase.unique())
    xy = d[["x", "y"]].values
    d["bloque"] = (
        (d.x // (km * 1000)).astype(int).astype(str)
        + "_"
        + (d.y // (km * 1000)).astype(int).astype(str)
    )
    groups = d.bloque.unique()
    y = d.clase.values
    folds = []
    cm = []
    for g in groups:
        test = d.bloque.values == g
        dist = cKDTree(xy[test]).query(xy)[0]
        train = (~test) & (dist >= 200 * km)
        check(set(y[train]) == set(lab) and not (train & test).any(), "Separación o clases")
        folds.append(
            dict(
                bloque=g,
                n_entrena=train.sum(),
                n_prueba=test.sum(),
                min_m=dist[train].min(),
                excluidos=(~(test | train)).sum(),
            )
        )
        mat = []
        for k, features in pred.items():
            X = d[features].to_numpy()
            mod = make_pipeline(
                StandardScaler(), LogisticRegression(C=1, class_weight="balanced", max_iter=3000)
            )
            mod.fit(X[train], y[train])
            yp = mod.predict(X[test])
            d.loc[test, "pred_" + k] = yp
            mat.append(confusion_matrix(y[test], yp, labels=lab))
        cm.append(mat)
    save(pd.DataFrame(folds), "09_pliegues_" + nombre)
    save(
        d[
            [
                "objectid",
                "x",
                "y",
                "clase",
                "nomenclat",
                "corredor",
                "bloque",
                "pred_A",
                "pred_B",
                "pred_C",
            ]
        ],
        "09_pred_" + nombre,
    )
    cm = np.asarray(cm)
    total = cm.sum(axis=0)

    def metric(m):
        return (
            2 * np.diagonal(m, axis1=-2, axis2=-1) / np.maximum(m.sum(-1) + m.sum(-2), 1)
        ).mean(-1)

    scores = metric(total)
    for i, k in enumerate(pred):
        check(np.isclose(scores[i], f1_score(y, d["pred_" + k], average="macro")), "macro-F1")
        z = pd.DataFrame(total[i], columns=lab)
        z.insert(0, "observada", lab)
        save(z, "09_matriz_" + nombre + "_" + k)
    rng = np.random.default_rng(20261225)
    counts = rng.multinomial(len(groups), np.ones(len(groups)) / len(groups), 5000)
    samples = np.einsum("ij,jklm->iklm", counts, cm)
    samples = samples[(samples[:, 0].sum(-1) > 0).all(-1)]
    check(len(samples) > 4500, "Pocos bloques por clase")
    values = metric(samples)
    rows = []
    for k, est, rep in zip(
        ["A", "B", "C", "B-A", "C-B"],
        np.r_[scores, np.diff(scores)],
        np.column_stack([values, np.diff(values, axis=1)]).T,
    ):
        low, high = np.quantile(rep, [0.025, 0.975])
        rows.append(
            dict(
                prueba=nombre,
                metrica=k,
                estimacion=est,
                li95=low,
                ls95=high,
                n=len(d),
                bloques=len(groups),
                replicas=len(rep),
                corredor=d.corredor.sum(),
            )
        )
    print(nombre, len(d), len(groups), scores, flush=True)
    return rows


def evaluar(out=EVAL):
    save = partial(guardar_csv, carpeta=out)
    d = pd.read_csv(out / "08_muestras.csv")
    rows = []
    with threadpool_limits(limits=1):
        for nombre, km, ano, v in [
            ("principal", 1, 2020, False),
            ("vegetacion", 1, 2020, True),
            ("bloques2", 2, 2020, False),
            ("julio21", 1, 2021, False),
        ]:
            rows += prueba(d, nombre, km, ano, v, out)
    save(pd.DataFrame(rows), "09_comparacion")
    a = pd.read_csv(out / "09_pred_principal.csv")
    stats = []
    for k in "ABC":
        labs = sorted(a.clase.unique())
        p, r0, f, n = precision_recall_fscore_support(
            a.clase, a["pred_" + k], labels=labs, zero_division=0
        )
        for i, l in enumerate(labs):
            chunk = a[a.clase == l]
            stats.append(
                dict(
                    modelo=k,
                    clase=l,
                    precision=p[i],
                    recall=r0[i],
                    F1=f[i],
                    n=n[i],
                    bloques=chunk.bloque.nunique(),
                    corredor=chunk.corredor.sum(),
                )
            )
    save(pd.DataFrame(stats), "09_clases")


if __name__ == "__main__":
    evaluar()
