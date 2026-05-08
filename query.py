from astroquery.gaia import Gaia

query = """
SELECT TOP 1000
    source_id,
    ra,
    dec,
    parallax,
    phot_g_mean_mag,
    bp_rp
FROM gaiadr3.gaia_source
WHERE parallax > 10
AND phot_g_mean_mag IS NOT NULL
AND bp_rp IS NOT NULL
"""

job = Gaia.launch_job_async(query)
stars = job.get_results()

print(stars[:5])
