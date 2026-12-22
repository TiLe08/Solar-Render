"""Reproduce the TIC 147346546 example from the public v1.0.0 release."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from .geometry import root

SID = "5388401961667825408"
SOURCE = "https://github.com/Belzedar94/gaia-dr4-lower-mass-gap-bh-candidate-and-eclipsing-triple/tree/v1.0.0"


def check_velocities(path, orbit, expected):
    with path.open(newline="") as stream:
        samples = []
        for row in csv.DictReader(stream):
            if row["source_id"] != SID:
                raise ValueError("Unexpected source in transit table")
            if row["rv_validity_flag"] != "true" or row["outlier_status"] not in ("", "0"):
                continue
            if 0 < float(row["radial_velocity_error"]) < 25:
                samples.append((float(row["obs_time_rv"]), float(row["radial_velocity"])))
    if len(samples) != expected or not samples:
        raise ValueError("Unexpected accepted transit count")
    t, rv = np.array(samples).T
    # TCB days from J2010.0 to relative TDB using the release's IAU constants.
    t = t - 1.550519768e-8*(t + 2455197.5 - 2443144.5003725) - 6.55e-5/86400
    mean = 2*np.pi*(t-orbit["Tp"])/orbit["P"]
    e = orbit["e"]
    anomaly = mean.copy()
    for _ in range(10):
        anomaly -= (anomaly - e*np.sin(anomaly) - mean)/(1 - e*np.cos(anomaly))
    nu = np.arctan2(np.sqrt(1-e*e)*np.sin(anomaly), np.cos(anomaly)-e)
    omega = np.deg2rad(orbit["w_deg"])
    pred = orbit["gam_gaia"] + orbit["K1"]*(np.cos(nu+omega) + e*np.cos(omega))
    rms = float(np.sqrt(np.mean((rv-pred)**2)))
    if not abs(rms - orbit["rms_rv_kms"]) < 1e-5:
        raise ValueError("Velocity residuals disagree with the published fit")
    return rms


def derive(star, orbit):
    gm = 1.3271244e11  # Solar GM in km^3 / s^2
    m1 = star["mass_flame"]
    m2 = root(lambda x: x**3/(x+m1)**2 - orbit["mf_dyn"], .1, 10)
    a = orbit["a1_au"]*(m1+m2)/m2
    periastron = a*(1-orbit["e"])
    radius = star["radius_flame"]*695700
    gravity = 1000*gm*m1/radius**2
    hp = 8.3144626*star["teff_gspphot"]/(1.3*gravity)  # km, mean particle mass 1.3 u
    return dict(m2_solar=m2, rg_km=gm*m2/299792.458**2, a_au=a, q_au=periastron,
                distance_km=149597870.7*periastron, radius_km=radius, scale_height_km=hp)


def extract(release):
    inputs = release / "inputs"
    star = json.loads((inputs / "catalog_and_controls.json").read_text())["ap_xp"][SID]
    results = json.loads((release / "outputs/verification_results.json").read_text())
    target = results["pillars"]["P1_BH_5388"]
    if str(target["sid"]) != SID or str(star["source_id"]) != SID:
        raise ValueError("Mismatched sources")
    orbit = target["map_dark"]
    path = inputs / "gaia_dr4" / f"EPOCH_PARAMETERS_RVS_SINGLE_{SID}.csv"
    rms = check_velocities(path, orbit, target["n_rv"])
    return dict(target=SID, source=SOURCE, branch="ap_xp", star=star, orbit=orbit,
                rv_count=target["n_rv"], rv_rms_kms=rms, **derive(star, orbit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    print(json.dumps(extract(parser.parse_args().release), indent=2, allow_nan=False))
