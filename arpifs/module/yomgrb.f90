      MODULE YOMGRB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    GRIB CODING DESCRIPTORS

! NLOCGRB - ECMWF LOCAL USAGE IDENTIFIER
! NTOTENS - TOTAL NUMBER OF FORCASTS IN ENSEMBLE
! NENSFNB - ENSAMBLE FORECAST NUMBER
! NSTEPLPP(II) - STEP FOR PREVIOUS P.P. OF VARIABLE WITH GRIB CODE II
! NSMAXNP - SUBTRUNCTATION FOR COMPLEX PACKING OF SPECTRAL COEFF
! NBITSSH - NUMBER OF BITS FOR PACKING SPECTRAL COEFF.
! NBITSGG - NUMBER OF BITS FOR PACKING GRID-POINT DATA
! NJDIAG  - SENSITIVITY DIAGNOSTIC NUMBER (1=>J1, 2=>J2, 3=>J3, 4=>J4)
! NJDOMAI - SENSITIVITY DIAGNOSTIC MASK REGION (0=>global, 1=>europe,
!                                               2=>N.H., 3=>S.H.)

! NGRB...  - GRIB codes according to ECMWF local Code Table 2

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
! NGRBSWL1 - 140 Soil wetness level 1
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
! NGRB159  - 159 Not used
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
! NGRBSWL2 - 171 Soil wetness level 2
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
! NGRBSWL3 - 184 Soil wetness level 3
! NGRBCCC  - 185 Convective cloud cocer
! NGRBLCC  - 186 Low cloud cover
! NGRBMCC  - 187 Medium cloud cover
! NGRBHCC  - 188 High cloud cover
! NGRB189  - 189 Not used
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
! NGRB208  - 208 Not used 
! NGRB209  - 209 Not used
! NGRB210  - 210 Not used
! NGRB211  - 211 Not used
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
! NGRBASQ  - 233 Apparent surface humiidity
! NGRBLSRH - 234 Logarithm of surface roughness length for heat
! NGRBSKT  - 235 Skin temperature
! NGRBSTL4 - 236 Soil temperature level 4
! NGRBSWL4 - 237 Soil wetness level 4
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

      INTEGER, PARAMETER :: JPN3SP=10 
      INTEGER, PARAMETER :: JPN2SP=4 

      INTEGER NSEC0(2) 
      INTEGER NSEC1(100) 
      INTEGER NSEC2SPP(22) 
      INTEGER NSEC2SPM(22) 
      INTEGER NSEC3(2) 
      INTEGER NSEC4(42) 
      INTEGER NGRBS3(0:JPN3SP) 
      INTEGER NGRBS2(0:JPN2SP) 
      INTEGER NSTEPLPP(128:255) 
      REAL RSEC3(2) 

      INTEGER,ALLOCATABLE:: NSEC2GG(:) 
      REAL,ALLOCATABLE:: RSEC2(:) 

      INTEGER MSEC0(2) 
      INTEGER MSEC1(100) 
      INTEGER MSEC2SPP(22) 
      INTEGER MSEC2SPM(22) 
      INTEGER MSEC3(2) 
      INTEGER MSEC4(42) 
      INTEGER MGRBS3(0:JPN3SP) 
      INTEGER MGRBS2(0:JPN2SP) 
      INTEGER MSTEPLPP(128:255) 
      REAL SSEC3(2) 

      INTEGER,ALLOCATABLE:: MSEC2GG(:) 
      REAL,ALLOCATABLE:: SSEC2(:) 

      INTEGER NLOCGRB 
      INTEGER NTOTENS 
      INTEGER NENSFNB 
      INTEGER NSMAXNP 
      INTEGER NBITSSH 
      INTEGER NBITSGG 
      INTEGER NJDIAG 
      INTEGER NJDOMAI 
      INTEGER NJITER 
      INTEGER MLOCGRB 
      INTEGER MTOTENS 
      INTEGER MENSFNB 
      INTEGER MSMAXNP 
      INTEGER MBITSSH 
      INTEGER MBITSGG 
      INTEGER MJDIAG 
      INTEGER MJDOMAI 
      INTEGER MJITER 

      INTEGER :: NGRB21   = 21 
      INTEGER :: NGRB22   = 22 
      INTEGER :: NGRB23   = 23 
      INTEGER :: NGRBAT   = 127
      INTEGER :: NGRBBV   = 128
      INTEGER :: NGRBZ    = 129 
      INTEGER :: NGRBT    = 130
      INTEGER :: NGRBU    = 131
      INTEGER :: NGRBV    = 132
      INTEGER :: NGRBQ    = 133
      INTEGER :: NGRBSP   = 134 
      INTEGER :: NGRBW    = 135 
      INTEGER :: NGRBTCW  = 136  
      INTEGER :: NGRBTCWV = 137  
      INTEGER :: NGRBVO   = 138
      INTEGER :: NGRBSTL1 = 139
      INTEGER :: NGRBSWL1 = 140
      INTEGER :: NGRBSD   = 141
      INTEGER :: NGRBLSP  = 142
      INTEGER :: NGRBCP   = 143
      INTEGER :: NGRBSF   = 144
      INTEGER :: NGRBBLD  = 145
      INTEGER :: NGRBSSHF = 146
      INTEGER :: NGRBSLHF = 147
      INTEGER :: NGRBCHAR = 148
      INTEGER :: NGRB149  = 149
      INTEGER :: NGRB150  = 150
      INTEGER :: NGRBMSL  = 151
      INTEGER :: NGRBLNSP = 152
      INTEGER :: NGRB153  = 153
      INTEGER :: NGRB154  = 154
      INTEGER :: NGRBD    = 155
      INTEGER :: NGRBGH   = 156
      INTEGER :: NGRBR    = 157
      INTEGER :: NGRBTSP  = 158
      INTEGER :: NGRB159  = 159
      INTEGER :: NGRBSDOR = 160
      INTEGER :: NGRBISOR = 161
      INTEGER :: NGRBANOR = 162
      INTEGER :: NGRBSLOR = 163
      INTEGER :: NGRBTCC  = 164
      INTEGER :: NGRB10U  = 165
      INTEGER :: NGRB10V  = 166
      INTEGER :: NGRB2T   = 167
      INTEGER :: NGRB2D   = 168
      INTEGER :: NGRBSSRD = 169
      INTEGER :: NGRBSTL2 = 170
      INTEGER :: NGRBSWL2 = 171
      INTEGER :: NGRBLSM  = 172
      INTEGER :: NGRBSR   = 173
      INTEGER :: NGRBAL   = 174
      INTEGER :: NGRBSTRD = 175
      INTEGER :: NGRBSSR  = 176
      INTEGER :: NGRBSTR  = 177
      INTEGER :: NGRBTSR  = 178
      INTEGER :: NGRBTTR  = 179
      INTEGER :: NGRBEWSS = 180
      INTEGER :: NGRBNSSS = 181
      INTEGER :: NGRBE    = 182 
      INTEGER :: NGRBSTL3 = 183
      INTEGER :: NGRBSWL3 = 184
      INTEGER :: NGRBCCC  = 185
      INTEGER :: NGRBLCC  = 186
      INTEGER :: NGRBMCC  = 187
      INTEGER :: NGRBHCC  = 188
      INTEGER :: NGRB189  = 189
      INTEGER :: NGRBEWOV = 190
      INTEGER :: NGRBNSOV = 191
      INTEGER :: NGRBNWOV = 192 
      INTEGER :: NGRBNEOV = 193 
      INTEGER :: NGRBTBT  = 194
      INTEGER :: NGRBLGWS = 195 
      INTEGER :: NGRBMGWS = 196 
      INTEGER :: NGRBGWD  = 197
      INTEGER :: NGRBSRC  = 198
      INTEGER :: NGRBVEG  = 199
      INTEGER :: NGRBVSO  = 200
      INTEGER :: NGRBMX2T = 201 
      INTEGER :: NGRBMN2T = 202 
      INTEGER :: NGRBO3   = 203
      INTEGER :: NGRBPAW  = 204
      INTEGER :: NGRBRO   = 205
      INTEGER :: NGRBTCO3 = 206 
      INTEGER :: NGRB207  = 207
      INTEGER :: NGRB208  = 208
      INTEGER :: NGRB209  = 209
      INTEGER :: NGRB210  = 210
      INTEGER :: NGRB211  = 211
      INTEGER :: NGRB212  = 212
      INTEGER :: NGRB213  = 213
      INTEGER :: NGRB214  = 214
      INTEGER :: NGRB215  = 215
      INTEGER :: NGRB216  = 216
      INTEGER :: NGRB217  = 217
      INTEGER :: NGRB218  = 218
      INTEGER :: NGRB219  = 219
      INTEGER :: NGRB220  = 220
      INTEGER :: NGRB221  = 221
      INTEGER :: NGRB222  = 222
      INTEGER :: NGRB223  = 223
      INTEGER :: NGRB224  = 224
      INTEGER :: NGRB225  = 225
      INTEGER :: NGRB226  = 226
      INTEGER :: NGRB227  = 227
      INTEGER :: NGRBTP   = 228
      INTEGER :: NGRBIEWS = 229
      INTEGER :: NGRBINSS = 230 
      INTEGER :: NGRBISHF = 231 
      INTEGER :: NGRBIE   = 232
      INTEGER :: NGRBASQ  = 233
      INTEGER :: NGRBLSRH = 234 
      INTEGER :: NGRBSKT  = 235
      INTEGER :: NGRBSTL4 = 236 
      INTEGER :: NGRBSWL4 = 237 
      INTEGER :: NGRBTSN  = 238
      INTEGER :: NGRBCSF  = 239
      INTEGER :: NGRBLSF  = 240
      INTEGER :: NGRB241  = 241
      INTEGER :: NGRB242  = 242
      INTEGER :: NGRBFAL  = 243
      INTEGER :: NGRBFSR  = 244
      INTEGER :: NGRBFLSR = 245 
      INTEGER :: NGRBCLWC = 246 
      INTEGER :: NGRBCIWC = 247 
      INTEGER :: NGRBCC   = 248
      INTEGER :: NGRB249  = 249 
      INTEGER :: NGRB250  = 250
      INTEGER :: NGRB251  = 251
      INTEGER :: NGRB252  = 252
      INTEGER :: NGRB253  = 253
      INTEGER :: NGRB254  = 254
      INTEGER :: NGRB255  = 255

!     ------------------------------------------------------------------
      END MODULE YOMGRB
