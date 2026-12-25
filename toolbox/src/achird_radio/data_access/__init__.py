"""Discovery, metadata queries, staging and retrieval for public archives.

Start with :func:`achird_radio.data_access.unified.search`, or go to an archive directly:

================  =====================================================================
Module            Archives
================  =====================================================================
registry          every archive, its protocols, its authentication and the origin of its endpoints
tap, vo           generic TAP/ADQL, SIAP, cone search, SSAP and DataLink clients
astron_vo         LoTSS, LoLSS, TGSS ADR, MSSS, LBCS, Apertif DR1 and WSRT products at vo.astron.nl
lta               LOFAR Long Term Archive: catalogue, StageIT, WebDAV downloads with macaroons
lofar_surveys     LoTSS DR1-DR3, deep fields, LoTSS-HR, LoLSS and LoDeSS products and cutouts
apertif           Apertif imaging DR1 and time-domain DR1/DR2
radio             NRAO, ALMA, CASDA, ATOA, MeerKAT/SARAO, GMRT, e-MERLIN
space             MAST (HST, JWST, Roman, TESS, Kepler/K2, GALEX), ESA archives, HEASARC, Chandra, XMM, Gaia
catalogs          VizieR, SIMBAD, NED, IRSA, SDSS and named survey catalogues
retrieve          bulk downloads with checksums, resume and per-host limits
================  =====================================================================
"""
