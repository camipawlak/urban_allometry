# Zenodo deposition — version notes

Appended to `_zenodo/description.txt` by `scripts/build-zenodo.sh`. Newest first.
Keep the two-space indent; the lines are copied into the description verbatim.

  2026-12-16
    wca_inventory_public.csv regenerated after a correction to the canopy-width
    filter. 6,714 canopy measurements were withdrawn; the 28,060 that remain are
    unchanged value for value. Trees carrying a canopy measurement: 34,773 ->
    28,059. The anomaly flags were recomputed with them: dbh_height_is_anom 370
    -> 346 records flagged, dbh_height_canopy_width_is_anom 9 -> 6;
    age_dbh_height_is_anom unchanged. Record, tree and species counts are
    unchanged at 2,263,235 / 904,768 / 198, and the ten columns are the same.
    DATA_DICTIONARY.md gained a note on what is withheld and why. The other two
    files are unchanged.

  2026-09-01
    First deposit of the location-free inventory release.
