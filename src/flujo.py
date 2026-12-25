"""Ejecutar desde la raíz con python src/flujo.py --help."""

import argparse
import hashlib
import shutil
import time
from pathlib import Path
import rutas as cfg

BASE = "https://github.com/valizcanos2/la-iguana/releases/download/so1-2020-2025/"


def correcto(p, datos):
    if not p.is_file() or p.stat().st_size != datos["bytes"]:
        return False
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest() == datos["sha256"]


def descargar(mes=None, verificar=False):
    import requests

    archivos = cfg.leer_json(cfg.DATOS / "archivos.json")
    cfg.SO1.mkdir(exist_ok=True, parents=True)
    if mes:
        nombre = f"SO1_LaIguana_{mes}.tif"
        archivos = {nombre: archivos[nombre]}
    for nombre, datos in archivos.items():
        p = cfg.SO1 / nombre
        if correcto(p, datos):
            print("Verificado", nombre)
            continue
        if verificar or p.exists():
            raise ValueError(
                f"Falta o no coincide {p}. Conserva las exportaciones propias en otro directorio."
            )
        tmp = p.with_suffix(".part")
        for intento in range(4):
            try:
                with requests.get(BASE + nombre, stream=True, timeout=(15, 240)) as res:
                    res.raise_for_status()
                    with tmp.open("wb") as f:
                        for chunk in res.iter_content(1024 * 1024):
                            f.write(chunk)
                if not correcto(tmp, datos):
                    raise IOError("SHA-256 incorrecto")
                tmp.replace(p)
                print("Descargado y verificado", nombre, flush=True)
                break
            except (requests.RequestException, IOError):
                if intento == 3:
                    raise
                time.sleep(2**intento)
    for nombre in ["manifest.json", "monthly_scene_counts.csv"]:
        if not (cfg.SO1 / nombre).exists():
            shutil.copyfile(cfg.DATOS / nombre, cfg.SO1 / nombre)


def terreno(red, dem, margenes):
    from SO2_hidrogeomorfologia import ejecutar as hidro
    from SO2_02_validacion_drenajes import ejecutar as calibrar
    from SO2_03_sensibilidad_riberena import ejecutar as riberas

    if any(d.exists() for d in (cfg.HIDRO, cfg.CAL, cfg.RIB, cfg.RAIZ / "SO2_piloto")):
        raise FileExistsError(
            "Ya existe una corrida de SO2. Para repetir, usa otro directorio IGUANA_WORK."
        )
    if not cfg.REF.exists():
        raise FileNotFoundError("Primero descarga julio de 2020")
    piloto = cfg.RAIZ / "SO2_piloto"
    for margen in ([2000, 8000] if margenes else []):
        hidro(dem, cfg.REF, cfg.RAIZ / f"SO2_margen_{margen}", margen_m=margen)
    hidro(dem, cfg.REF, piloto, margen_m=4000)
    datos = piloto / "hidro_SO1_10m.tif"
    cal = calibrar(datos, cfg.CAL, red=red)
    calibrar(datos, cfg.RAIZ / "SO2_02_sin_borde", red=red, excluir_borde=True)
    hidro(dem, cfg.REF, cfg.HIDRO, margen_m=4000, area_km2=cal["area_seleccionada_km2"])
    riberas(cfg.HIDRO / "hidro_SO1_10m.tif", cfg.RIB)


def temporal():
    import SO3_espectrotemporal as so3

    estado = so3.auditoria(cfg)
    resultados = so3.mapas(estado)
    so3.tendencias(estado)
    so3.complemento(estado, resultados)
    cfg.ACTIVA.write_text(estado[3].name, encoding="utf8")
    print("Corrida activa", estado[3])


def comparar(demo):
    import preparar
    import evaluar

    destino = cfg.RAIZ / "demo" if demo else cfg.EVAL
    if demo:
        destino.mkdir(parents=True, exist_ok=True)
        for f in ["08_muestras.csv", "metadatos.json"]:
            shutil.copyfile(cfg.DATOS / f, destino / f)
    else:
        preparar.preparar()
    evaluar.evaluar(destino)
    print("Resultados", destino / "09_comparacion.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="etapa", required=True)
    for opt in ["descargar", "verificar"]:
        sub.add_parser(opt).add_argument(
            "--mes",
            choices=sorted(
                n.removeprefix("SO1_LaIguana_")[:7]
                for n in cfg.leer_json(cfg.DATOS / "archivos.json")
            ),
            metavar="AAAA-MM",
        )
    p = sub.add_parser("so2")
    p.add_argument("--dem", type=Path, default=cfg.DATOS / "dem.tif")
    p.add_argument("--red", type=Path, default=cfg.DATOS / "igac.tif")
    p.add_argument("--margenes", action="store_true")
    for opt in ["so1", "so3", "evaluar", "demo"]:
        sub.add_parser(opt)
    args = parser.parse_args()
    if args.etapa in ["descargar", "verificar"]:
        descargar(args.mes, args.etapa == "verificar")
    elif args.etapa == "so1":
        from crear_cubo_xarray import abrir_cubo

        print(abrir_cubo(cfg.SO1))
    elif args.etapa == "so2":
        terreno(args.red, args.dem, args.margenes)
    elif args.etapa == "so3":
        temporal()
    else:
        comparar(args.etapa == "demo")
