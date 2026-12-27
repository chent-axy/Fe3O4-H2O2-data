"""对照源文件检查课设的结构、几何统计及分支能差。只读取数据。"""
import csv
import hashlib
import re
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ase.io import read

import measure


BASE = Path(__file__).resolve().parent
CP2K = BASE / "cp2k"
ENDPOINTS = {"R": "R-g037", "I": "I-g001", "P1": "P1-g033"}
MEV_PER_HARTREE = 27211.3838565563


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def check_jobs():
    energies, structures = {}, {}
    for row in rows(CP2K / "index.csv"):
        name = row["job"]
        folder = CP2K / f"round{row['round']}" / "jobs" / name
        source = (folder / "run.inp").read_bytes()
        if hashlib.sha256(source).hexdigest() != row["input_sha256"]:
            raise ValueError(f"{name} 输入文件校验失败")
        block = source.decode().split("&COORD", 1)[1].split("&END COORD", 1)[0]
        coords = [line.split()[1:] for line in block.splitlines() if line.strip()]
        atoms = read(folder / "start.xyz")
        np.testing.assert_allclose(atoms.positions, np.array(coords, float), atol=1e-8, rtol=0)
        structures[name] = atoms
        log = (folder / "run.out").read_text(encoding="utf8")
        energy = re.findall(r"ENERGY\| Total FORCE_EVAL.*?\[hartree\]\s+([-\d.]+)", log)
        if len(energy) != 1 or "PROGRAM ENDED AT" not in log:
            raise ValueError(f"{name} 输出文件不完整")
        energies[name] = float(energy[0])
        np.testing.assert_allclose(energies[name], float(row["energy_Ha"]), atol=1e-10, rtol=0)
    print(f"{len(energies)} 组 CP2K 输入、坐标和单点能量核对通过")
    return energies, structures


def check_geometry(jobs):
    structures = {}
    for state, job in ENDPOINTS.items():
        vasp = read(BASE / "vasp" / state / "1w/CONTCAR.txt", format="vasp")
        for method, raw in [("VASP", vasp), ("CP2K", jobs[job])]:
            atoms = measure.load(method, state)
            np.testing.assert_array_equal(raw.numbers, atoms.numbers)
            np.testing.assert_allclose(raw.cell, atoms.cell, atol=1e-8, rtol=0)
            delta = raw.get_scaled_positions() - atoms.get_scaled_positions()
            np.testing.assert_allclose((delta - np.rint(delta)) @ atoms.cell, 0, atol=1e-7)
            structures[method, state] = atoms
    with TemporaryDirectory() as tmp:
        original = measure.BASE
        measure.BASE = Path(tmp)
        (measure.BASE / "data").mkdir()
        try:
            measure.measure(structures)
            for file in ("distances.csv", "neighbours.csv", "angles.csv"):
                saved = rows(BASE / "data" / file)
                computed = rows(measure.BASE / "data" / file)
                for left, right in zip(saved, computed, strict=True):
                    for key, value in left.items():
                        if value != right[key]:
                            np.testing.assert_allclose(float(value), float(right[key]), atol=1e-8, rtol=0)
        finally:
            measure.BASE = original
    print("六个 CIF 与原始坐标一致，距离、近邻和角度表复核通过")


def check_branches(energies, structures):
    tables = CP2K / "round7/tables"
    jobs = {(r["upper"], r["deep"], r["branch"]): r["job"] for r in rows(tables / "jobs.csv")}
    gaps = {}
    for row in rows(tables / "pairs.csv"):
        upper, deep = row["upper"], row["deep"]
        new, reverse = [jobs[upper, deep, branch] for branch in ("new", "I")]
        np.testing.assert_allclose(structures[new].positions, structures[reverse].positions, rtol=0, atol=1e-8)
        np.testing.assert_allclose(measure.distance(structures[new], 96, 97), float(row["OO_A"]), atol=1e-7)
        gap = (energies[new] - energies[reverse]) * MEV_PER_HARTREE
        np.testing.assert_allclose(gap, float(row["gap_meV"]), atol=1e-6)
        gaps[upper, deep] = gap
    effects = []
    for row in rows(tables / "effects.csv"):
        fixed = row["fixed"]
        change = [gaps["40", fixed] - gaps["38", fixed], gaps[fixed, "40"] - gaps[fixed, "38"]]
        np.testing.assert_allclose(change, [float(row["change_upper_meV"]), float(row["change_deep_meV"])], atol=1e-6)
        effects.append(change)
    upper, deep = np.mean(effects, axis=0)
    print(f"仅换反应面 {upper:+.2f} meV， 仅换深层 {deep:+.2f} meV")


if __name__ == "__main__":
    energies, structures = check_jobs()
    check_geometry(structures)
    check_branches(energies, structures)
