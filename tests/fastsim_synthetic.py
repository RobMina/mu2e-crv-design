"""Synthetic CRV inputs for the fastsim-marked tests (copied from mu2e-fastsim crv/tests/test_design.py): a two-sector
counters file, flat lookup tables and a downward muon sample. No Mu2e inputs. Import only after mu2e-fastsim is
known to be importable."""
from __future__ import annotations

import numpy as np

from crvfastsim.design import fom as F
from crvfastsim.design import optics as O
from crvfastsim.reco import coinc as C
from crvfastsim.response import photons as PH

COUNTERS = """
vector<string> crs.sectorNames = {"A", "B"};
int crs.nLayers = 4;
double crs.scintillatorBarThickness = 19.80;
double crs.scintillatorBarWidth = 51.34;
double crs.layerOffset = 42;
double crs.gapLarge = 0.2;
double crs.gapSmall = 0.0;
double crs.gapBetweenModules = 3.66;
vector<double> crs.gapBetweenLayers = {9.525, 9.525, 9.525};
string crs.absorberMaterialName = "G4_Al";
vector<double> crs.layerDirectionA = {0, 1, 0};
vector<double> crs.gapDirectionA = {0, 0, 1};
vector<double> crs.offsetDirectionA = {0, 0, -1};
double crs.scintillatorBarLengthA = 3000;
int crs.nModulesA = 3;
int crs.nCountersPerModuleA = 16;
vector<double> crs.firstCounterA = {0, 3000, 0};
vector<double> crs.layerDirectionB = {-1, 0, 0};
vector<double> crs.gapDirectionB = {0, 0, 1};
vector<double> crs.offsetDirectionB = {0, 0, -1};
double crs.scintillatorBarLengthB = 2000;
int crs.nModulesB = 2;
int crs.nCountersPerModuleB = 16;
vector<double> crs.firstCounterB = {-2000, 1500, 0};
"""


def table(name="3000_0", reflector=0, length=3000.0):
    ex = np.linspace(0, 9.64, 5)
    ey = np.linspace(-25.42, 25.42, 9)
    ez = np.linspace(-length / 2, length / 2, 31)
    zc = 0.5 * (ez[1:] + ez[:-1]) + length / 2
    prob = np.ones((4, 8, 30)) * 0.0005 * np.exp(-zc / 4000.0)[None, None, :]
    return O.TableModel(name, prob, ex, ey, ez, (9.64, 25.42, length / 2), 4000.0, reflector)


def ctx(counters):
    sec = {"A": PH.SectorConfig("3000_0", 0, 30482.0), "B": PH.SectorConfig("3000_1", 1, 39794.0)}
    cuts = {n: C.SectorCuts(8, 10, 20, -6, 6, 3, 3, 0, 250, 0) for n in sec}
    ctx = F.Context(counters=counters, sectors=sec, cuts=cuts)
    ctx.tables = {"3000_0": table(), "3000_1": table("3000_1", 1)}
    return ctx


def muons(n=4000, seed=1):
    rng = np.random.default_rng(seed)
    o = np.stack([rng.uniform(-2500, 500, n), np.full(n, 6000.0), rng.uniform(-200, 5000, n)], 1)
    d = np.stack([rng.normal(0, 0.3, n), -np.ones(n), rng.normal(0, 0.3, n)], 1)
    d /= np.linalg.norm(d, axis=1)[:, None]
    return dict(origin=o, direction=d, p=rng.uniform(500, 5000, n))
