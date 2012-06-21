MODULE YOMGRB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    GRIB CODING DESCRIPTORS

! NLOCGRB - ECMWF LOCAL USAGE IDENTIFIER
! NTOTENS - TOTAL NUMBER OF FORCASTS IN ENSEMBLE
! NENSFNB - ENSAMBLE FORECAST NUMBER
! NSTREAM - EXPLICIT STREAM NUMBER (OR ZERO FOR DEFAULT STREAMS TO BE USED)
! NSYSTEM - FOR USE IN SEASONAL STREAM (DIFFERENT OPERATIONAL SYSTEMS)
! NMETHOD - FOR USE IN SEASONAL STREAM (DIFFERENT ENSEMBLES)
! NCONSENSUS - FOR MULTI_ANALYSIS STREAM (1 if consensus)
! NDWD    - FOR MULTI_ANALYSIS STREAM (1 if DWD analysis used)
! NMFR    - FOR MULTI_ANALYSIS STREAM
! NNCEP   - FOR MULTI_ANALYSIS STREAM
! NUKM   - FOR MULTI_ANALYSIS STREAM
! NSTEPLPP(II) - STEP FOR PREVIOUS P.P. OF VARIABLE WITH GRIB CODE II
! NSMAXNP - SUBTRUNCTATION FOR COMPLEX PACKING OF SPECTRAL COEFF
! NBITSSH - NUMBER OF BITS FOR PACKING SPECTRAL COEFF.
! NBITSGG - NUMBER OF BITS FOR PACKING GRID-POINT DATA
! NJDIAG  - SENSITIVITY DIAGNOSTIC NUMBER (1=>J1, 2=>J2, 3=>J3, 4=>J4)
! NJDOMAI - SENSITIVITY DIAGNOSTIC MASK REGION (0=>global, 1=>europe,
!                                               2=>N.H., 3=>S.H.)

! NGRB...  - GRIB codes according to ECMWF local Code Table 2

! NGRBTH   -   3 Potential Temperature
! NGRBPV   -  60 Potential Vorticity
! NGRBCVL  -  27 Low vegetation cover
! NGRBCVH  -  28 High vegetation cover
! NGRBTVL  -  29 Low vegetation type
! NGRBTVH  -  30 High vegetation type
! NGRBCI   -  31 Sea ice cover
! NGRBASN  -  32 Snow albedo
! NGRBRSN  -  33 Snow density
! NGRBSST  -  34 Sea surface temperature
! NGRBISTL1-  35 Ice surface temperature layer 1
! NGRBISTL2-  36 Ice surface temperature layer 2
! NGRBISTL3-  37 Ice surface temperature layer 3
! NGRBISTL4-  38 Ice surface temperature layer 4
! NGRBSWL1 -  39 Volumetric soil water content layer 1
! NGRBSWL2 -  40 Volumetric soil water content layer 2
! NGRBSWL3 -  41 Volumetric soil water content layer 3      
! NGRBSWL4 -  42 Volumetric soil water content layer 4 
! NGRBES   -  44 Evaporation of snow
! NGRBSMLT -  45 Snow melt
! NGRB10FG -  49 gust at 10 m level
! NGRBLSPF -  50 large scale precipitation fraction 

! NGRBSPAR -  57 surface PARadiation
! NGRBSUVB -  58 surface UV-B radiation
! NGRBCAPE -  59 convect.avail.potential energy
!
! Codes for 2D and 3D extra fields
! NGRBMINXTRA  to NGRBMAXXTRA
!   
! NGRBAT   - 127 Atmospheric tide
! NGRBBV   - 128 Budget values
! NGRBZ    - 129 Geopotential (at the surface orography)
! NGRBT    - 130 Temperature
! NGRBU    - 131 U-velocity
! NGRBV    - 132 V-velocity
! NGRBQ    - 133 Specific humidity
! NGRBSP   - 134 Surface pressure
! NGRBW    - 135 Vertical velocity
! NGRBTCW  - 136 Total column water
! NGRBTCWV - 137 Total column water vapour
! NGRBVO   - 138 Vorticity (relative)
! NGRBSTL1 - 139 Surface temperature level 1
! NGRBSD   - 141 Snow depth
! NGRBLSP  - 142 Large scale precipitation
! NGRBCP   - 143 Convective precipitation
! NGRBSF   - 144 Snow fall
! NGRBBLD  - 145 Boundary layer dissipation
! NGRBSSHF - 146 Surface sensible heat flux
! NGRBSLHF - 147 Surface latent heat flux
! NGRBCHAR - 148 Charnock parameter 
! NGRB149  - 149 Not used
! NGRB150  - 150 Not used
! NGRBMSL  - 151 Mean sea level pressure
! NGRBLNSP - 152 Log surface pressure
! NGRB153  - 153 Not used
! NGRB154  - 154 Not used
! NGRBD    - 155 Divergence
! NGRBGH   - 156 Height (geopotential)
! NGRBR    - 157 Relative humidity
! NGRBTSP  - 158 Tendency of surface pressure
! NGRBBLH  - 159 Boundary layer height
! NGRBSDOR - 160 Standard deviation of orography
! NGRBISOR - 161 Anisotropy of subgrid scale orography
! NGRBANOR - 162 Angle of subgrid scale orography
! NGRBSLOR - 163 Slope of subgrid scale orography
! NGRBTCC  - 164 Total cloud cover
! NGRB10U  - 165 10 metre u wind
! NGRB10V  - 166 10 metre v wind
! NGRB2T   - 167 2 metre temperature
! NGRB2D   - 168 2 metre dewpoint temperature
! NGRBSSRD - 169 Surface solar radiation downwards
! NGRBSTL2 - 170 Soil temperature level 2
! NGRBLSM  - 172 Land/sea mask
! NGRBSR   - 173 Surface roughness
! NGRBAL   - 174 Albedo
! NGRBSTRD - 175 Surface thermal radiation downwards
! NGRBSSR  - 176 Surface solar radiation
! NGRBSTR  - 177 Surface thermal radiation
! NGRBTSR  - 178 Top solar radiation
! NGRBTTR  - 179 Top thermal radiation
! NGRBEWSS - 180 U-stress
! NGRBNSSS - 181 V-stress
! NGRBE    - 182 Evaporation
! NGRBSTL3 - 183 Soil temperature level 3
! NGRBCCC  - 185 Convective cloud cocer
! NGRBLCC  - 186 Low cloud cover
! NGRBMCC  - 187 Medium cloud cover
! NGRBHCC  - 188 High cloud cover
! NGRBSUND - 189 Sunshine duration
! NGRBEWOV - 190 EW component of sub-grid scale orographic variance
! NGRBNSOV - 191 NS component of sub-grid scale orographic variance
! NGRBNWOV - 192 NWSE component of sub-grid scale orographic variance
! NGRBNEOV - 193 NESW component of sub-grid scale orographic variance
! NGRBTBT  - 194 Brightness temperature (K)
! NGRBLGWS - 195 Latitudinal component of gravity wave stress
! NGRBMGWS - 196 Meridional component of gravity wave stress
! NGRBGWD  - 197 Gravity wave dissipation
! NGRBSRC  - 198 Skin reservoir content
! NGRBVEG  - 199 Percentage of vegetation
! NGRBVSO  - 200 variance of sub-grid scale orogrophy
! NGRBMX2T - 201 Maximum temperature at 2m since last post-processing
! NGRBMN2T - 202 Minimum temperature at 2m since last post-processing
! NGRBO3   - 203 Ozone mixing ratio (EC prognostic ozone)
! NGRBPAW  - 204 Precipitation analysis weights
! NGRBRO   - 205 Runoff
! NGRBTCO3 - 206 Total column ozone 
! NGRB207  - 207 Not used
! NGRBTSRC - 208 Top solar radiation clear sky 
! NGRBTTRC - 209 Top thermal radiation clear sky
! NGRBSSRC - 210 Surface solar radiation clear sky
! NGRBSTRC - 211 Surface thermal radiation clear sky
! NGRB212  - 212 Not used
! NGRB213  - 213 Not used
! NGRB214  - 214 Not used
! NGRB215  - 215 Not used
! NGRB216  - 216 Not used
! NGRB217  - 217 Not used
! NGRB218  - 218 Not used
! NGRB219  - 219 Not used
! NGRB220  - 210 Not used
! NGRB221  - 221 Not used
! NGRB222  - 222 Not used
! NGRB223  - 223 Not used
! NGRB224  - 224 Not used
! NGRB225  - 225 Not used
! NGRB226  - 226 Not used
! NGRB227  - 227 Not used
! NGRBTP   - 228 Total precipitation
! NGRBIEWS - 229 Intantaneous X-surface stress
! NGRBINSS - 230 Intantaneous Y-surface stress
! NGRBISHF - 231 Intantaneous surface heat flux
! NGRBIE   - 232 Intantaneous moisture flux (evaporation)
! NGRBLSRH - 234 Logarithm of surface roughness length for heat
! NGRBSKT  - 235 Skin temperature
! NGRBSTL4 - 236 Soil temperature level 4
! NGRBTSN  - 238 Temperature of snow layer
! NGRBCSF  - 239 Convective snow-fall
! NGRBLSF  - 240 Large scale snow-fall
! NGRB241  - 241 Not used
! NGRB242  - 242 Not used
! NGRBFAL  - 243 Forecast albedo
! NGRBFSR  - 244 Forecast surface roughness
! NGRBFLSR - 245 Forecast logarithm of surface roughness for heat
! NGRBCLWC - 246 Cloud liquid water content
! NGRBCIWC - 247 Cloud ice water content
! NGRBCC   - 248 Cloud cover
! NGRBMONT - 053 Montgomery Geopotential
! NGRBPTHPV- 054 Pressure on Theta and PV surfaces

! NGRBSP2, NGRBSP3 - Grib codes for fields in SPA2 and SPA3

INTEGER_M, PARAMETER :: JPN3SP=10
INTEGER_M, PARAMETER :: JPN2SP=4

INTEGER_M :: NSEC0(2)
INTEGER_M :: NSEC1(100)
INTEGER_M :: NSEC2SPP(22)
INTEGER_M :: NSEC2SPM(22)
INTEGER_M :: NSEC3(2)
INTEGER_M :: NSEC4(42)
INTEGER_M :: NGRBS3(0:JPN3SP)
INTEGER_M :: NGRBS2(0:JPN2SP)
INTEGER_M :: NSTEPLPP(255)
REAL_B :: RSEC3(2)

INTEGER_M,ALLOCATABLE:: NSEC2GG(:)
REAL_B,ALLOCATABLE:: RSEC2(:)

INTEGER_M :: MSEC0(2)
INTEGER_M :: MSEC1(100)
INTEGER_M :: MSEC2SPP(22)
INTEGER_M :: MSEC2SPM(22)
INTEGER_M :: MSEC3(2)
INTEGER_M :: MSEC4(42)
INTEGER_M :: MGRBS3(0:JPN3SP)
INTEGER_M :: MGRBS2(0:JPN2SP)
REAL_B :: SSEC3(2)

INTEGER_M,ALLOCATABLE:: MSEC2GG(:)
REAL_B,ALLOCATABLE:: SSEC2(:)

INTEGER_M, ALLOCATABLE :: NGRBSP2(:), NGRBSP3(:)

INTEGER_M :: NLOCGRB
INTEGER_M :: NTOTENS
INTEGER_M :: NENSFNB
INTEGER_M :: NSTREAM
INTEGER_M :: NSYSTEM
INTEGER_M :: NMETHOD
INTEGER_M :: NCONSENSUS
INTEGER_M :: NDWD
INTEGER_M :: NMFR
INTEGER_M :: NNCEP
INTEGER_M :: NUKM
INTEGER_M :: NSMAXNP
INTEGER_M :: NBITSSH
INTEGER_M :: NBITSGG
INTEGER_M :: NJDIAG
INTEGER_M :: NJDOMAI
INTEGER_M :: NJITER
INTEGER_M :: MLOCGRB
INTEGER_M :: MTOTENS
INTEGER_M :: MENSFNB
INTEGER_M :: MSMAXNP
INTEGER_M :: MBITSSH
INTEGER_M :: MBITSGG
INTEGER_M :: MJDIAG
INTEGER_M :: MJDOMAI
INTEGER_M :: MJITER

INTEGER_M :: NGRBTH   =  3
INTEGER_M :: NGRB21   = 21
INTEGER_M :: NGRB22   = 22
INTEGER_M :: NGRB23   = 23
INTEGER_M :: NGRBCVL  = 27
INTEGER_M :: NGRBCVH  = 28
INTEGER_M :: NGRBTVL  = 29
INTEGER_M :: NGRBTVH  = 30
INTEGER_M :: NGRBCI   = 31
INTEGER_M :: NGRBASN  = 32
INTEGER_M :: NGRBRSN  = 33
INTEGER_M :: NGRBSST  = 34
INTEGER_M :: NGRBISTL1= 35
INTEGER_M :: NGRBISTL2= 36
INTEGER_M :: NGRBISTL3= 37
INTEGER_M :: NGRBISTL4= 38
INTEGER_M :: NGRBSWL1 = 39
INTEGER_M :: NGRBSWL2 = 40
INTEGER_M :: NGRBSWL3 = 41
INTEGER_M :: NGRBSWL4 = 42
INTEGER_M :: NGRBES   = 44
INTEGER_M :: NGRBSMLT = 45
INTEGER_M :: NGRB10FG = 49
INTEGER_M :: NGRBLSPF = 50
INTEGER_M :: NGRBSPAR = 57
INTEGER_M :: NGRBSUVB = 58
INTEGER_M :: NGRBCAPE = 59
INTEGER_M :: NGRBPV   = 60

INTEGER_M :: NGRBMINXTRA  = 080
INTEGER_M :: NGRBMAXXTRA  = 120
INTEGER_M :: NGRB080  = 080
INTEGER_M :: NGRB081  = 081
INTEGER_M :: NGRB082  = 082
INTEGER_M :: NGRB083  = 083
INTEGER_M :: NGRB084  = 084
INTEGER_M :: NGRB085  = 085
INTEGER_M :: NGRB086  = 086
INTEGER_M :: NGRB087  = 087
INTEGER_M :: NGRB088  = 088
INTEGER_M :: NGRB089  = 089
INTEGER_M :: NGRB090  = 090
INTEGER_M :: NGRB091  = 091
INTEGER_M :: NGRB092  = 092
INTEGER_M :: NGRB093  = 093
INTEGER_M :: NGRB094  = 094
INTEGER_M :: NGRB095  = 095
INTEGER_M :: NGRB096  = 096
INTEGER_M :: NGRB097  = 097
INTEGER_M :: NGRB098  = 098
INTEGER_M :: NGRB099  = 099
INTEGER_M :: NGRB100  = 100
INTEGER_M :: NGRB101  = 101
INTEGER_M :: NGRB102  = 102
INTEGER_M :: NGRB103  = 103
INTEGER_M :: NGRB104  = 104
INTEGER_M :: NGRB105  = 105
INTEGER_M :: NGRB106  = 106
INTEGER_M :: NGRB107  = 107
INTEGER_M :: NGRB108  = 108
INTEGER_M :: NGRB109  = 109
INTEGER_M :: NGRB110  = 110
INTEGER_M :: NGRB111  = 111
INTEGER_M :: NGRB112  = 112
INTEGER_M :: NGRB113  = 113
INTEGER_M :: NGRB114  = 114
INTEGER_M :: NGRB115  = 115
INTEGER_M :: NGRB116  = 116
INTEGER_M :: NGRB117  = 117
INTEGER_M :: NGRB118  = 118
INTEGER_M :: NGRB119  = 119
INTEGER_M :: NGRB120  = 120

INTEGER_M :: NGRBAT   = 127
INTEGER_M :: NGRBBV   = 128
INTEGER_M :: NGRBZ    = 129
INTEGER_M :: NGRBT    = 130
INTEGER_M :: NGRBU    = 131
INTEGER_M :: NGRBV    = 132
INTEGER_M :: NGRBQ    = 133
INTEGER_M :: NGRBSP   = 134
INTEGER_M :: NGRBW    = 135
INTEGER_M :: NGRBTCW  = 136
INTEGER_M :: NGRBTCWV = 137
INTEGER_M :: NGRBVO   = 138
INTEGER_M :: NGRBSTL1 = 139
INTEGER_M :: NGRBSD   = 141
INTEGER_M :: NGRBLSP  = 142
INTEGER_M :: NGRBCP   = 143
INTEGER_M :: NGRBSF   = 144
INTEGER_M :: NGRBBLD  = 145
INTEGER_M :: NGRBSSHF = 146
INTEGER_M :: NGRBSLHF = 147
INTEGER_M :: NGRBCHAR = 148
INTEGER_M :: NGRB149  = 149
INTEGER_M :: NGRB150  = 150
INTEGER_M :: NGRBMSL  = 151
INTEGER_M :: NGRBLNSP = 152
INTEGER_M :: NGRB153  = 153
INTEGER_M :: NGRB154  = 154
INTEGER_M :: NGRBD    = 155
INTEGER_M :: NGRBGH   = 156
INTEGER_M :: NGRBR    = 157
INTEGER_M :: NGRBTSP  = 158
INTEGER_M :: NGRBBLH  = 159
INTEGER_M :: NGRBSDOR = 160
INTEGER_M :: NGRBISOR = 161
INTEGER_M :: NGRBANOR = 162
INTEGER_M :: NGRBSLOR = 163
INTEGER_M :: NGRBTCC  = 164
INTEGER_M :: NGRB10U  = 165
INTEGER_M :: NGRB10V  = 166
INTEGER_M :: NGRB2T   = 167
INTEGER_M :: NGRB2D   = 168
INTEGER_M :: NGRBSSRD = 169
INTEGER_M :: NGRBSTL2 = 170
INTEGER_M :: NGRBLSM  = 172
INTEGER_M :: NGRBSR   = 173
INTEGER_M :: NGRBAL   = 174
INTEGER_M :: NGRBSTRD = 175
INTEGER_M :: NGRBSSR  = 176
INTEGER_M :: NGRBSTR  = 177
INTEGER_M :: NGRBTSR  = 178
INTEGER_M :: NGRBTTR  = 179
INTEGER_M :: NGRBEWSS = 180
INTEGER_M :: NGRBNSSS = 181
INTEGER_M :: NGRBE    = 182
INTEGER_M :: NGRBSTL3 = 183
INTEGER_M :: NGRBCCC  = 185
INTEGER_M :: NGRBLCC  = 186
INTEGER_M :: NGRBMCC  = 187
INTEGER_M :: NGRBHCC  = 188
INTEGER_M :: NGRBSUND = 189
INTEGER_M :: NGRBEWOV = 190
INTEGER_M :: NGRBNSOV = 191
INTEGER_M :: NGRBNWOV = 192
INTEGER_M :: NGRBNEOV = 193
INTEGER_M :: NGRBTBT  = 194
INTEGER_M :: NGRBLGWS = 195
INTEGER_M :: NGRBMGWS = 196
INTEGER_M :: NGRBGWD  = 197
INTEGER_M :: NGRBSRC  = 198
INTEGER_M :: NGRBVEG  = 199
INTEGER_M :: NGRBVSO  = 200
INTEGER_M :: NGRBMX2T = 201
INTEGER_M :: NGRBMN2T = 202
INTEGER_M :: NGRBO3   = 203
INTEGER_M :: NGRBPAW  = 204
INTEGER_M :: NGRBRO   = 205
INTEGER_M :: NGRBTCO3 = 206
INTEGER_M :: NGRB207  = 207
INTEGER_M :: NGRBTSRC = 208
INTEGER_M :: NGRBTTRC = 209
INTEGER_M :: NGRBSSRC = 210
INTEGER_M :: NGRBSTRC = 211
INTEGER_M :: NGRB212  = 212
INTEGER_M :: NGRB213  = 213
INTEGER_M :: NGRB214  = 214
INTEGER_M :: NGRB215  = 215
INTEGER_M :: NGRB216  = 216
INTEGER_M :: NGRB217  = 217
INTEGER_M :: NGRB218  = 218
INTEGER_M :: NGRB219  = 219
INTEGER_M :: NGRB220  = 220
INTEGER_M :: NGRB221  = 221
INTEGER_M :: NGRB222  = 222
INTEGER_M :: NGRB223  = 223
INTEGER_M :: NGRB224  = 224
INTEGER_M :: NGRB225  = 225
INTEGER_M :: NGRB226  = 226
INTEGER_M :: NGRB227  = 227
INTEGER_M :: NGRBTP   = 228
INTEGER_M :: NGRBIEWS = 229
INTEGER_M :: NGRBINSS = 230
INTEGER_M :: NGRBISHF = 231
INTEGER_M :: NGRBIE   = 232
INTEGER_M :: NGRBLSRH = 234
INTEGER_M :: NGRBSKT  = 235
INTEGER_M :: NGRBSTL4 = 236
INTEGER_M :: NGRBTSN  = 238
INTEGER_M :: NGRBCSF  = 239
INTEGER_M :: NGRBLSF  = 240
INTEGER_M :: NGRB241  = 241
INTEGER_M :: NGRB242  = 242
INTEGER_M :: NGRBFAL  = 243
INTEGER_M :: NGRBFSR  = 244
INTEGER_M :: NGRBFLSR = 245
INTEGER_M :: NGRBCLWC = 246
INTEGER_M :: NGRBCIWC = 247
INTEGER_M :: NGRBCC   = 248
INTEGER_M :: NGRB249  = 249
INTEGER_M :: NGRB250  = 250
INTEGER_M :: NGRB251  = 251
INTEGER_M :: NGRB252  = 252
INTEGER_M :: NGRB253  = 253
INTEGER_M :: NGRB254  = 254
INTEGER_M :: NGRB255  = 255
INTEGER_M :: NGRBMONT = 053
INTEGER_M :: NGRBPTHPV= 054

!     ------------------------------------------------------------------
END MODULE YOMGRB
