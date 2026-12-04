"""Gaia DR4 checks (archive: gea.esac.esa.int, ADQL over TAP sync).

1. Target check for TIC 308184057 (Gaia DR3 5223463775709403520): DR4 astrometry/RUWE,
   multiplicity flags, non-single-star and exoplanet-candidate entries, Gaia variability
   and planetary-transit classifications, and the same for neighbours within 30".
2. Survey check: Gaia DR4 exoplanet candidates and planetary-transit detections on the
   southern sky (dec < -15), compared with the NASA Exoplanet Archive TOI and
   confirmed-planet tables, so that unregistered candidates can be listed.

Frozen search criteria are not changed; this is an independent test.
Usage: python gaia_dr4_check.py  -> results/gaia_dr4/*.csv
"""
import hashlib, io, os, sys, time
import numpy as np, pandas as pd, requests

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
OUT = "results/gaia_dr4"
DR3_ID = 5223463775709403520
RA, DEC = 130.41031849011165, -68.96737135271921


def adql(q, tries=40):
    # Cache each answer so that an interrupted run resumes without repeating queries
    cache = f"{OUT}/cache/{hashlib.sha1(q.encode()).hexdigest()[:16]}.csv"
    if os.path.exists(cache):
        return pd.read_csv(cache)
    for i in range(tries):
        try:
            r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=600)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                d = pd.read_csv(io.StringIO(r.text))
                os.makedirs(os.path.dirname(cache), exist_ok=True)
                d.to_csv(cache, index=False)
                return d
            err = r.text[:300]
            if r.status_code == 400:  # bad query (e.g. unknown table or column): do not retry
                break
        except Exception as e:
            err = str(e)
        time.sleep(min(60, 10 * (i + 1)))  # archive queue limits (HTTP 429) right after release
    raise RuntimeError(f"ADQL failed: {err}\n{q}")


def target():
    nb = adql(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id = {DR3_ID}")
    nb.to_csv(f"{OUT}/target_dr3_neighbourhood.csv", index=False)
    print("DR3->DR4 match:\n", nb.to_string(index=False))
    sid = int(nb.sort_values("angular_distance").source_id.iloc[0])
    src = adql(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id = {sid}")
    src.to_csv(f"{OUT}/target_gaia_source.csv", index=False)
    print("\nDR4 gaia_source:\n", src.T.to_string(header=False))
    hits = {}
    for t in ["gaia_exoplanet_candidates", "nss_two_body_orbit", "nss_acceleration_astro", "nss_multiplicity",
              "nss_resolved_pair", "nss_non_linear_spectro", "rvs_two_body_orbit", "vari_summary",
              "vari_planetary_transit", "vari_eclipsing_binary", "vari_rotation_modulation",
              "vari_classifier_result"]:
        try:
            d = adql(f"SELECT * FROM gaiadr4.{t} WHERE source_id = {sid}")
            hits[t] = len(d)
            if len(d):
                d.to_csv(f"{OUT}/target_{t}.csv", index=False)
                print(f"\n{t}:\n", d.T.to_string(header=False)[:3000])
        except RuntimeError as e:
            hits[t] = f"error: {str(e)[:80]}"
    print("\nTarget table hits:", hits)
    nbr = adql("SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe, parallax, "
               f"DISTANCE(POINT(ra, dec), POINT({RA}, {DEC}))*3600 AS sep FROM gaiadr4.gaia_source "
               f"WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({RA}, {DEC}, {30/3600})) ORDER BY sep")
    nbr.to_csv(f"{OUT}/target_neighbours_30arcsec.csv", index=False)
    print("\nNeighbours within 30\":\n", nbr.to_string(index=False))
    return sid, hits


def survey():
    pl = adql("SELECT e.*, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax FROM gaiadr4.gaia_exoplanet_candidates AS e "
              "JOIN gaiadr4.gaia_source AS g ON g.source_id = e.source_id")
    pl.to_csv(f"{OUT}/exoplanet_candidates_all.csv", index=False)
    pt = adql("SELECT v.*, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax FROM gaiadr4.vari_planetary_transit AS v "
              "JOIN gaiadr4.gaia_source AS g ON g.source_id = v.source_id WHERE g.dec < -15")
    pt.to_csv(f"{OUT}/planetary_transit_south.csv", index=False)
    print(f"\nDR4 exoplanet candidates: {len(pl)} (origins: {pl.origin.value_counts().to_dict() if 'origin' in pl else '?'})")
    print(f"DR4 planetary-transit detections with dec < -15: {len(pt)}")
    # Known lists from the NASA Exoplanet Archive (cone match 5")
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    known = []
    for tab, ra, de in [("toi", "ra", "dec"), ("pscomppars", "ra", "dec")]:
        r = requests.get(base, params=dict(query=f"select {ra} as ra, {de} as dec from {tab}", format="csv"), timeout=300)
        known.append(pd.read_csv(io.StringIO(r.text)))
    known = pd.concat(known).dropna()
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    kc = SkyCoord(known.ra.values * u.deg, known.dec.values * u.deg)
    for name, d in [("exoplanet_candidates_all", pl), ("planetary_transit_south", pt)]:
        if not len(d):
            continue
        c = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
        _, sep, _ = c.match_to_catalog_sky(kc)
        d["known_nasa_5arcsec"] = sep.arcsec < 5
        if "known_system" in d:
            d["known_any"] = d.known_nasa_5arcsec | d.known_system.notna()
        else:
            d["known_any"] = d.known_nasa_5arcsec
        new = d[~d.known_any]
        new.to_csv(f"{OUT}/{name}_not_in_nasa_lists.csv", index=False)
        print(f"{name}: {len(d)} total, {int(d.known_any.sum())} already known, {len(new)} not in NASA TOI/planet lists")
    # Southern K/M dwarfs among unregistered exoplanet candidates
    if len(pl):
        km = pl[(pl.dec < -15) & (pl.bp_rp > 1.0) & (pl.parallax > 0) & ~pl.known_any]
        km.to_csv(f"{OUT}/exoplanet_candidates_south_KM_unregistered.csv", index=False)
        print(f"Southern K/M (BP-RP>1.0) DR4 exoplanet candidates not in NASA lists: {len(km)}")
    return pl, pt


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    target()
    if "--target-only" not in sys.argv:
        survey()
