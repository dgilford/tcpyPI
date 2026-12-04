# Constants file supporting tcpyPI: Potential Intensity Calculation in Python
#
# Last updated 5/14/20
# 

#
#   ***  Define constants   ***
#

# Thermodynamic Constants
CPD=1005.7       # [J/kg.K] Specific heat of dry air at constant pressure
CPV=1870.0       # [J/kg.K] Specific heat of water vapor at constant pressure
# Specific heat of liquid water, CL: deliberately set below its physical value.
#
# The physical value is about 4190 J/kg.K, but tcpyPI uses 2500 J/kg.K, as do
# all of Emanuel's pcmin codes (where 4190 is also left commented out). The value
# comes from Emanuel's convection scheme, CONVECT. Its version 4.3c notes (2002)
# say CL "was reduced from its true value of 4190 J/Kg/K to an artificially low
# value of 2500 J/Kg/K" to reduce a warm bias of lifted parcels in the upper
# troposphere in tests against TOGA COARE IFA data. Its documentation adds that
# the value is "intentional and should not be changed". pcmin computes its lifted
# parcel with the same thermodynamics and kept the value. We have found no
# justification for it specific to potential intensity.
#
# CL enters the parcel calculation in two places:
#   - the latent heat, Lv = ALV0 + (CPV - CL)*(T - 273.15), which is also used
#     below freezing, so a smaller CL makes Lv grow less as the parcel cools;
#   - in reversible ascent, the heat capacity of the condensate the parcel
#     carries, which gives heat back to the parcel as it cools.
# In both, a smaller CL makes the lifted parcel cooler aloft, lowering CAPE and PI.
# With CL = 4190 instead (default reversible ascent), VMAX in tropical ocean
# columns of data/sample_data.nc with VMAX > 40 m/s rises by about 2 m/s (3%)
# on average, and PMIN falls by about 7 hPa.
#
# References:
#   https://texmex.mit.edu/pub/emanuel/CONVECT4/convect_history.pdf (v4.3c entry)
#   https://texmex.mit.edu/pub/emanuel/CONVECT4/reference.pdf (section A)
#CL=4190.0       # [J/kg.K] Specific heat of liquid water (physical value)
CL=2500.0        # [J/kg.K] Specific heat of liquid water, as tuned by Emanuel (see above)
CPVMCL=CPV-CL
RV=461.5         # [J/kg.K] gas constant of water vapor
RD=287.04        # [J/kg.K] gas constant of dry air
EPS=RD/RV        # [unitless] epsilon, the ratio of gas constants
ALV0=2.501e6     # [J/kg] latent heat of vaporization at 0 degrees C

# pLCL Empirical Parameters
A=1669.0
B=122.0

# PI Auxiliaries
b=2.0        # Exponent for estimating azimuthal velocity in the eye, V=V_m(r/r_m)**b (Emanuel 1995, EQN. 25)
ptop=50      # Pressure below which sounding is ignored (hPa)