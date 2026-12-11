"""Synthetic placement world for the fastsim-marked tests (copied from mu2e-fastsim crv/tests/test_design_placement.py):
one sector between synthetic upstream/downstream shielding and a hall floor. No Mu2e inputs. Import only after
mu2e-fastsim is known to be importable."""
from __future__ import annotations

import numpy as np

from crvfastsim.design import fom as F
from crvfastsim.design import module as M
from crvfastsim.design import optics as O
from crvfastsim.design import placement as P
from crvfastsim.reco import coinc as C
from crvfastsim.response import photons as PH


# one horizontal sector A (layers along +y, modules along +z, counters along x): stock stack from y = -22.6
# (strongback) to 101.05 (cover), z 0..418.4
COUNTERS = """
vector<string> crs.sectorNames = {"A"};
int crs.nSectors = 1;
int crs.nLayers = 4;
double crs.scintillatorBarThickness = 19.80;
double crs.scintillatorBarWidth = 51.34;
double crs.layerOffset = 0;
double crs.gapLarge = 0.2;
double crs.gapSmall = 0.0;
double crs.gapBetweenModules = 3.66;
vector<double> crs.gapBetweenLayers = {9.525, 9.525, 9.525};
string crs.absorberMaterialName = "G4_Al";
double crs.aluminumSheetThickness = 3.175;
double crs.strongBackThickness = 12.7;
double crs.CMBOffset = 15.0;
double crs.CMBHalfThickness = 5.0;
vector<double> crs.layerDirectionA = {0, 1, 0};
vector<double> crs.gapDirectionA = {0, 0, 1};
vector<double> crs.offsetDirectionA = {0, 0, 1};
double crs.scintillatorBarLengthA = 1800;
int crs.nModulesA = 2;
int crs.nCountersPerModuleA = 4;
vector<double> crs.firstCounterA = {0, 0, 25.67};
bool crs.sipmsAtSide0A = true;
bool crs.sipmsAtSide1A = true;
"""
# a concrete block above A (y 260..860, z 0..500) and a 1-inch borated-poly sheet between (y 137.3..162.7)
UPSTREAM = """
int ExtShieldUpstream.numberOfBoxTypes = 2;
int ExtShieldUpstream.nBoxType1 = 1;   // Block label  TEST-1
int ExtShieldUpstream.nBoxType2 = 1;   // Borated poly: test sheet
vector<double> ExtShieldUpstream.dimsType1 = {2400, 600, 500};
vector<double> ExtShieldUpstream.dimsType2 = {2400, 500, 25.4};
vector<double> ExtShieldUpstream.tolsType1 = {0, 0, 0};
vector<double> ExtShieldUpstream.tolsType2 = {0, 0, 0};
string ExtShieldUpstream.materialType1 = "CONCRETE_MARS";
string ExtShieldUpstream.materialType2 = "Polyethylene092B050d095";
vector<double> ExtShieldUpstream.centerType1Box1 = {0, 560, 250};
vector<double> ExtShieldUpstream.centerType2Box1 = {0, 150, 250};
string ExtShieldUpstream.orientationType2Box1 = "100";
double ExtShieldUpstream.OpenDistance = 0.0;
double ExtShieldUpstream.FrameGap = 0.0;
"""
# one T-block far away (exercises the extrusion reader)
DOWNSTREAM = """
int ExtShieldDownstream.numberOfBoxTypes = 1;
int ExtShieldDownstream.nBoxType1 = 1;
vector<double> ExtShieldDownstream.outlineType1UVerts = {680.8,680.8,223.6,223.6,-223.6,-223.6,-680.8,-680.8};
vector<double> ExtShieldDownstream.outlineType1VVerts = {-452.2,-5,-5,452.2,452.2,-5,-5,-452.2};
double ExtShieldDownstream.lengthType1 = 3851;
vector<double> ExtShieldDownstream.tolsType1 = {5.0,5.0,9.5};
string ExtShieldDownstream.materialType1 = "CONCRETE_MARS";
vector<double> ExtShieldDownstream.centerType1Box1 = {0, 0, 20000};
string ExtShieldDownstream.orientationType1Box1 = "103";
"""
HALL = "double yOfFloorSurface.below.mu2eOrigin = -100;\n"
# 6 x 30 mm counters with 30 mm absorbers: the stack grows from 123.65 to 345.875 mm
THICK = M.Design(n_layers=6, thickness=30.0, absorber=30.0)


def world(tmp_path):
    """(paths, PlacementConfig) of the synthetic world written under tmp_path."""
    paths = {}
    for name, text in (("counters", COUNTERS), ("up", UPSTREAM), ("down", DOWNSTREAM), ("hall", HALL)):
        p = tmp_path / f"{name}.txt"
        p.write_text(text)
        paths[name] = str(p)
    cfg = P.PlacementConfig(upstream=paths["up"], downstream=paths["down"], hall=paths["hall"], stagger_mm=(0.0,))
    return paths, cfg


def ctx(counters):
    sec = {"A": PH.SectorConfig("3000_0", 0, 30482.0)}
    cuts = {"A": C.SectorCuts(8, 10, 20, -6, 6, 3, 3, 0, 250, 0)}
    ctx = F.Context(counters=counters, sectors=sec, cuts=cuts)
    ex, ey = np.linspace(0, 9.64, 5), np.linspace(-25.42, 25.42, 9)
    ez = np.linspace(-900, 900, 31)
    prob = np.ones((4, 8, 30)) * 0.0005
    ctx.tables = {"3000_0": O.TableModel("3000_0", prob, ex, ey, ez, (9.64, 25.42, 900.0), 4000.0, 0)}
    return ctx


def muons(n=3000, seed=2):
    rng = np.random.default_rng(seed)
    o = np.stack([rng.uniform(-800, 800, n), np.full(n, 3000.0), rng.uniform(10, 450, n)], 1)
    d = np.stack([rng.normal(0, 0.05, n), -np.ones(n), rng.normal(0, 0.05, n)], 1)
    d /= np.linalg.norm(d, axis=1)[:, None]
    return dict(origin=o, direction=d, p=rng.uniform(1000, 5000, n))
