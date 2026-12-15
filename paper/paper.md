---
title: 'DamageScanner: A Python package for natural hazard risk assessments'
tags:
  - Python
  - natural hazards
  - damage
  - exposure
  - risk
authors:
  - name: Elco E. Koks
    corresponding: true # (This is how to denote the corresponding author)
    orcid: 0000-0002-4953-4527
    affiliation: 1 # (Multiple affiliations must be quoted)
  - given-names: Hans
    dropping-particle: de
    surname: Moel
    orcid: 0000-0002-6826-1974
    affiliation: 1 # (Multiple affiliations must be quoted)
  - given-names: Jens
    dropping-particle: de
    surname: Bruijn
    orcid: 0000-0003-3961-6382
    affiliation: 1
affiliations:
 - name: Water & Climate Risk, Institute for Environmental Studies, Vrije Universiteit Amsterdam, The Netherlands
   index: 1
date: 1 March 2026
bibliography: paper.bib

---
# Summary

The severity and frequency of natural hazards is increasing globally [@ipcc2023]. A good understanding of the risk to buildings and assets from hazards such as extreme precipitation, record-breaking temperatures, and severe landslides is essential to develop evidence-based risk-reducing measures. To do so, we require easy-to-use and hazard-agnostic tools that allow us to compute the natural hazard risk for any place in the world. Examples are a local rainfall event, or a large-scale earthquake event. While the magnitude and intensity of such events differ greatly, the computational workflow to estimate those impacts does not. As such, `DamageScanner` has been developed as a simple and ready-to-use framework to allow exposure, damage and risk assessments either through user-defined input, or simply using public data as a starting point. 

# Statement of need

`DamageScanner` is a Python package to perform exposure, damage and risk assessments for natural hazards and climate extremes. It focusses on making the calculations easy and computationally efficient. The exposure data can be both raster- and vector-based. `DamageScanner` is designed to be small, supporting both direct use and integration in larger frameworks or models, supporting researchers and hazard risk modellers. It is also easily used by students in (introductory) courses on geospatial analysis and natural hazard risk modelling. It has already been used in a number of scientific publications [@Koksetal2019 ; @KoksHaer2020], European projects [@MIRACA2023] and integrated into other Python packages and models (e.g., `GEB` @Bruijn2023).

# State of the field         

Several open-source tools exist for natural hazard risk assessments, of which the `climada` framework [@Aznar2019; @Bresch2021] is one of the most well-known open-source tools. The `climada` framework is a widely-used Python ecosystem to perform large-scale risk assessment for various hazards. It allows for a multitude of use cases and contains a wide range of submodules to tailor specific needs within the natural hazard risk domain [@Muhlhofer2023 ; @Riedel2024], all of which is maintained by dedicated software engineers. While the `climada` framework is commendable and widely used, the large ecosystem and the many dependencies within the several submodules also make it less flexible for integration within other use cases. 

As such, `DamageScanner` has been continuously developed independently, for several reasons. Firstly, it has evolved organically to tailor specific use cases within several projects. For example, the original `DamageScanner` was built to perform raster-based damage assessments, mostly using land use information, in combination with flood hazard maps [@Klijn2007; @DeMoel2012]. The current generation of `DamageScanner` has, for example, been further developed to be integrated into several infrastructure and built environment risk and resilience modelling pipelines, such as @Koksetal2019, @VanOosterhout2023, and @Ye2024.   

Secondly, with the rise of publicly-available object-based data, in particular due to OpenStreetMap (OSM) [@OpenStreetMap], a need arose to efficiently perform large-scale object-based damage calculations [@VanGinkel2021; @Koksetal2019]. These object-based damage and risk assessment are, however, much more computationally intensive due to the complexity of exact intersections of vector and raster data. `DamageScanner` fills a gap here by providing an open-access approach to easily perform such risk assessment on top of existing object information (see the Software Design section for an explanation of this workflow).

Thirdly, geospatial information of natural hazards and climate extremes are stored in a range of different formats ranging from GeoTiffs and NetCDFs, to vector-based representations of earthquake intensities and flood depths. To model the impacts across those hazards within the same modelling framework, a tool was needed that can readily read and use different data storage formats. 

# Software design

`DamageScanner` is implemented in Python with a core design philosophy focused on simplicity. In its most simple form (as described in \autoref{fig:figure1}), the user only needs to define four key inputs: (i) vector-based objects (e.g., buildings) or a raster-based land use map, (ii) a raster-based hazard-intensity map (e.g., a flood depth or wind speed), (iii) the maximum damages for each of the objects or land uses, and (iv) a set of vulnerability or fragility curves that describe the relation between the hazard intensity metric (e.g., the flood depth or the wind speed) and the potential impact to the specific objects or land uses in the applied assessment. 

![Software architecture of the DamageScanner package.\label{fig:figure1}](figure1.png){width="90%"}

`DamageScanner` can directly read most hazard maps using a provided file path (i.e., any format read by rasterio or xarray like GeoTiff or NetCDF), or they can be pre-loaded through the `xarray` package. Some examples from the public domain include Joint Research Centre (JRC) global flood maps [@Baugh2024] and United States Geological Survey (USGS) ShakeMap [@ShakeMap]. It is recommended to clip the hazard data to the area of interest before running `DamageScanner`. 

For the vulnerability curves, `DamageScanner` can read all table-like data that can be read by `pandas` [@reback2020pandas; @mckinney-proc-scipy-2010], such as CSV and Excel files. The structure of the data is essential; the first column should always represent the hazard intensity that corresponds with the hazard information (e.g., centimeters of inundation, maximum gust speeds in m/s). The following columns should then provide one or multiple vulnerability curves for each object/element considered in the analysis (e.g., different road, building or land-use types). Most vulnerability information is structured in such a manner [@Nirandjan2024].

For the maximum damages, a file structure should be provided which links each object/element within the analysis to its maximum reconstruction/replacement value. The recommended structure is a left column with each object/element, and a right column with this maximum damage value.

The final piece of input information is the exposure data, either as raster or vector. Depending on the data type, `DamageScanner` will perform a raster or a vector-based damage assessment. Given its wide-use in OSM-based damage and risk assessments, `DamageScanner` allows to directly read OSM data through the `download.py` and `osm.py` scripts. Vector data can contain (Multi)Polygon, (Multi)LineString or Point geometries. It is important to ensure that the maximum damage values reflect these geometry types. More specifically, objects stored as Polygons will require maximum damage values in cost per square metre (m²), objects stored as LineStrings will require maximum damages values in meters, whereas objects stored as Points will require maximum damage values for the entire object.

Finally, if multiple return periods are available within the hazard data, one can estimate the potential natural hazard risk, which is computed as the area under the probability-exceedence loss curve through a trapezoid approach. The code-snippet below provides an example of the direct use of `DamageScanner`.

```python
from damagescanner.core import DamageScanner

# Paths to input files
hazard = "path/to/hazard_data.tif"
feature_data = "path/to/exposure_data.shp"
curves = "path/to/vulnerability_curves.csv"
maxdam = "path/to/maxdam.csv"

# Initialize
scanner = DamageScanner(hazard, feature_data, curves, maxdam)

# Damage Assessment for single hazard
damage_results = scanner.calculate()

# Calculate risk using multiple hazard maps
hazard_dict = {
    10: "hazard_10.tif",
    50: "hazard_50.tif",
    100: "hazard_100.tif"
}

risk_results = scanner.risk(hazard_dict)

# Perform exposure-only calculation
# Curves and maxdam must be empty DataFrames for exposure-only
scanner = DamageScanner(hazard, feature_data, pd.DataFrame(), pd.DataFrame())
exposed = scanner.exposure()

```

When running `DamageScanner`, there are two potential issues to consider. The first, and most common issue when running `DamageScanner` is consistency in the Coordinate Reference System (CRS). To reduce the risk of a potentially unsuccessful completion, it is recommended to ensure that both hazard and exposure information is stored in the same CRS.  The second common issue relates to multiple geometries of the same object type. For example, when using OSM data, school facilities can be stored as both Points or Polygons. However, the maximum damages for a specific asset type can only refer to one geometry type (i.e., either damages per square meter, or per entire asset). As such, one either needs to convert all assets of the same object type into the same geometry type, or one should make unique object types for the different geometry types (and match maximum damages accordingly).

# Research impact statement

`DamageScanner` has demonstrated significant research impact and grown both its user base and contributor community since its initial release in 2019. It has been the basis of several academic papers (e.g., @Koksetal2019; @VanOosterhout2023; @Ye2024) and European and international research projects (e.g., Horizon Europe MIRACA [@MIRACA2023] and Ticca4Danu [@TiCCA4Danu2025]). Moreover, it is integrated into multiple university courses, at undergraduate (e.g., BSc Earth, Economics & Sustainability) and graduate level (e.g., MSc Hydrology & MSc UNIGIS), to teach students the basics of performing natural hazard risk assessments.

# AI usage disclosure
Generative AI tools were used to support the development of the test environment for `DamageScanner` (in addition to manual tests), the docstrings throughout the package (which were manually checked), and the preliminary versions of Figure 1. 

# Acknowledgements
This project has received funding from the European Union’s Horizon Europe research and innovation programme (Grant Agreement No. 101093854), NWO Dutch Research Council (Veni Grant No. VI.Veni.194.033), the World Bank and the Asian Development Bank.

# References
