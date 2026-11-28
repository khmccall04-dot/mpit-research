# Reference register
## Verified source discovery in current discussion (not yet imported as benchmark data)
- OpenFlexure open hardware: https://openflexure.org/ ; paper https://pmc.ncbi.nlm.nih.gov/articles/7249832/
- OPTImAL optical projection tomography: https://pmc.ncbi.nlm.nih.gov/articles/PMC11448604/
- UC2 modular microscopy: https://www.nature.com/articles/s41467-020-19447-9
- NIST DTSA-II: https://www.nist.gov/services-resources/software/nist-dtsa-ii (includes references comparing simulated and measured EDS spectra)
- Geant4 electron backscatter validation: https://arxiv.org/abs/1502.01507 ; https://twiki.cern.ch/twiki/bin/view/Geant4/BasckscatteringTest
- PENELOPE backscatter validation: https://digitalcommons.usu.edu/microscopy/vol10/iss3/2/
- G4-Med benchmarking: https://pmc.ncbi.nlm.nih.gov/articles/PMC8054528/ ; https://pmc.ncbi.nlm.nih.gov/articles/PMC12059550/
- CASINO and DTSA-II used for SEM nano-CT design: https://pmc.ncbi.nlm.nih.gov/articles/PMC10455682/

## Earlier discussion leads — require independent full-text/claim verification before relying on exact scope, date, performance or novelty
- Dodecahedral SEM detector: https://academic.oup.com/jmicro/article/75/4/364/8489048
- Multi-energy deconvolution SEM: https://pubmed.ncbi.nlm.nih.gov/27957576/
- Energy-filtered 4D STEM: https://doi.org/10.1038/s41598-020-74434-w
- STEM-EELS tomography: https://pubmed.ncbi.nlm.nih.gov/19246157/
- COLTRIMS review: https://doi.org/10.1002/andp.202100134
- PIXE/STIM tomography: https://www.sciencedirect.com/science/article/abs/pii/S0168583X07014772
- Geant4: https://geant4.web.cern.ch/ ; example lead https://geant4.web.cern.ch/docs/advanced_examples_doc/example_stim_pixe_tomography
- Patent leads: US7847267B2, US8232523B2, EP2708874A1, EP3203494A1, EP3240013A1, WO2022125469A1, US20220099600A1, US12237147B2. Search https://patents.google.com/ by publication number. No legal conclusion or claim chart yet.

## Bundled experimental benchmark

- The 440 nm neutral-glass transmission dataset transcribes Table 6 from Mavrodineanu (1972), with the reprint used to verify the final digits. The dataset records incidence angles, nominal thicknesses, transmittances, and the specimen uncertainty inputs still needed. [Original article](https://doi.org/10.6028/jres.076A.037) · [NIST SP 260-116](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication260-116.pdf)

For each imported dataset, preserve the source DOI or URL, table or figure identifier, original files, transcription method, units, geometry, calibration, uncertainties, and comparison code when available.

## Optical projection calibration and datasets

- De Deene (2019) describes switchable illumination and reference normalization in optical CT. Raw matched-band data and the companion calibration frames have not been located. [Optical CT scanning for experimental demonstration](https://doi.org/10.1088/1361-6404/aaf94c)
- Dark- and flat-field correction followed by the negative logarithm is a standard projection preprocessing approach. [Learned denoising with simulated and experimental low-dose CT data](https://pmc.ncbi.nlm.nih.gov/articles/PMC12780174/)
- Two-band diffraction data with a known phantom are available for future wave-propagation work. [Optical diffraction microphantom data](https://zenodo.org/records/7233563)
- Rodríguez-Dueñas and Bernal-Muñoz provide measured single-red-band optical CT sinograms. These are a candidate for a one-band reconstruction check. [Optical CT archive](https://doi.org/10.5281/zenodo.23484086)
- Perelli and Andersen provide experimental energy-resolved projections and geometry for an iodine-concentration phantom. The fan-beam geometry and X-ray spectrum require their own reconstruction model. [Experimental spectral X-ray CT archive](https://doi.org/10.5281/zenodo.4482071)

## Spectral decomposition and regularization prior art

- Alvarez and Macovski established energy-selective basis reconstruction for X-ray CT. [Energy-selective reconstructions](https://doi.org/10.1088/0031-9155/21/5/002)
- AAPM Task Group 291 reviews multienergy acquisition and noise amplification in material separation. [Multienergy CT report](https://doi.org/10.1002/mp.14157)
- Perelli and Andersen report a regularized spectral CT method with numerical and experimental comparisons. MPIT's ridge study is a simple optical-model baseline for a different measurement geometry. [Regularization by denoising](https://doi.org/10.1098/rsta.2020.0191)

## Optical material design references

- Manufacturer reference internal-transmittance tables for BG40 at 1 mm and OG515 at 3 mm supported a preliminary band-pair calculation. The values describe bulk reference glass. Independent measurements of each actual batch are needed for reconstruction. [SCHOTT BG40](https://us.shop.schott.com/advanced-optics/en/Matt-Filter-Plates/BG40/c/glass-BG40) · [SCHOTT OG515](https://us.shop.schott.com/advanced-optics/en/Matt-Filter-Plates/OG515/c/glass-OG515)

## Published benchmarks added in v0.1.5

- Rodríguez-Dueñas and Bernal-Muñoz published complementary photodiode-voltage profiles and their reconstruction notebook. MPIT uses the 90-view recording for the exploratory angular coverage comparison. [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13722072/) · [Data](https://doi.org/10.5281/zenodo.23484086)
- Akbari compiled measurements of bulk backscatter coefficients as a function of normal-incidence electron energy. The comparison uses exactly 20 keV and preserves each source block. The archive and article Table 3 list gold at atomic number 74. NIST lists gold at 79. [Article](https://doi.org/10.1002/mp.16604) · [CC BY 4.0 data](https://doi.org/10.5281/zenodo.7810951) · [NIST gold](https://pml.nist.gov/PhysRefData/Handbook/Tables/goldtable1_a.htm)
- The Reuter expression is a fit to Heinrich's 20 keV data. It supplies a descriptive empirical baseline for bulk targets. [NASA Technical Reports Server, equation 3.2](https://ntrs.nasa.gov/api/citations/19970037699/downloads/19970037699.pdf)
- Ali and Rogers report electron backscatter benchmarks for EGSnrc. The companion Carleton user code can serve as a source for scoring electron yield, angles, and energies in future matched-engine runs. [Benchmark article](https://physics.carleton.ca/sites/default/files/clrp/databases/backscatter/AR08.pdf) · [EGSnrc user code](https://physics.carleton.ca/clrp/backscatter.html)
- Goto archived physical UV-visible measurements of individual dyes and their equimolar mixture. It is a candidate for an independent optical spectroscopy benchmark once the raw files and concentrations are verified. [Data](https://doi.org/10.17632/jp2j9hz6v9.2)
