"""Descarga pública por lotes, limitada a la ventana de la microcuenca."""

import requests, json, time
from rutas import FUENTE as base

base.mkdir(exist_ok=True, parents=True)
url = "https://www.medellin.gov.co/servidormapas/rest/services/ambiente_dllo_sost/VM_CoberturasTerrestres2021/MapServer/0/query"


def get(params):
    for n in range(4):
        try:
            x = requests.get(url, params=params, timeout=80)
            x.raise_for_status()
            v = x.json()
            if "error" in v:
                raise ValueError(v["error"])
            return v
        except Exception as e:
            print(str(e)[:280], flush=True)
            if n == 3:
                raise
            time.sleep(2**n)


def descargar():
    args = dict(
        geometry="424350,691220,436590,699980",
        inSR=32618,
        geometryType="esriGeometryEnvelope",
        spatialRel="esriSpatialRelIntersects",
        where="1=1",
    )
    ids = sorted(get(dict(**args, returnIdsOnly="true", f="json"))["objectIds"])
    print(len(ids), flush=True)
    if (base / "ids.json").is_file() and json.loads((base / "ids.json").read_text()) != ids:
        raise RuntimeError(
            "El servicio cambió. Usa otro IGUANA_WORK para conservar la versión local."
        )
    (base / "ids.json").write_text(json.dumps(ids))
    for i in range(0, len(ids), 500):
        p = base / f"parte_{i:06}.geojson"
        if p.exists():
            continue
        data = get(
            dict(
                **args,
                orderByFields="objectid ASC",
                resultOffset=i,
                resultRecordCount=500,
                outFields="*",
                outSR=4326,
                f="geojson",
            )
        )
        print(i, len(data["features"]), flush=True)
        p.write_text(json.dumps(data, ensure_ascii=False), encoding="utf8")
        time.sleep(0.2)
    seen = {
        x["properties"]["objectid"]
        for p in base.glob("*.geojson")
        for x in json.loads(p.read_text(encoding="utf8"))["features"]
    }
    missing = sorted(set(ids) - seen)
    print("Pendientes", len(missing))
    for n in range(0, len(missing), 80):
        lote = missing[n : n + 80]
        data = get(
            dict(objectIds=",".join(map(str, lote)), outFields="*", outSR=4326, f="geojson")
        )
        print("Recuperados", len(data["features"]))
        (base / f"extra_{lote[0]}.geojson").write_text(
            json.dumps(data, ensure_ascii=False), encoding="utf8"
        )

        seen.update(x["properties"]["objectid"] for x in data["features"])
    if set(ids) - seen:
        raise RuntimeError("La consulta municipal está incompleta. Repite la descarga.")
    print("Polígonos recuperados:", len(ids))


if __name__ == "__main__":
    descargar()
