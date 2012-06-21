SUBROUTINE RRTM_RRTM_140GP_MCICA &
 &( KIDIA , KFDIA , KLON , KLEV, KCOLS, KCLDCOL ,&
 &  PAER  , PAPH  , PAP  , &
 &  PTS   , PTH   , PT   , &
 &  PEMIS , PEMIW,&
 &  PQ    , PCCO2 , POZN , &
 &  PCLDF , PTAUCLD, PCLFR,&
 &  PEMIT , PFLUX , PFLUC  &
 &  )  

! *** This program is the driver for the McICA version of RRTM_LW, 
!     the AER rapid model.  

!     For each atmosphere the user wishes to analyze, this routine
!     a) calls ECRTATM to read in the atmospheric profile 
!     b) calls SETCOEF to calculate various quantities needed for 
!        the radiative transfer algorithm
!     c) calls RTRN to do the radiative transfer calculation for
!        clear or cloudy sky
!     d) writes out the upward, downward, and net flux for each
!        level and the heating rate for each layer

!     JJMorcrette 20050110 McICA version revisited (changes in RRTM_ECRT, RRTM_RTRN)

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARRRTM  , ONLY : JPBAND   ,JPXSEC   ,JPGPT    ,JPLAY    ,&
 & JPINPX  
!------------------------------Arguments--------------------------------

! Input arguments

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON! Number of atmospheres (longitudes) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV! Number of atmospheric layers 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA ! First atmosphere index
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA ! Last atmosphere index
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOLS ! Number of columns on which to perform RT
                                          ! should be the same as number of g-points, JPGPT
INTEGER(KIND=JPIM),INTENT(IN)    :: KCLDCOL(KLON) ! cloudy column index: 1=cloud, 0: clear    

REAL(KIND=JPRB)   ,INTENT(IN)    :: PAER(KLON,6,KLEV) ! Aerosol optical thickness
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) ! Interface pressures (Pa)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) ! Layer pressures (Pa)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON) ! Surface temperature (JK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTH(KLON,KLEV+1) ! Interface temperatures (JK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) ! Layer temperature (JK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KLON) ! Non-window surface emissivity
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIW(KLON) ! Window surface emissivity
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) ! H2O specific humidity (mmr)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCO2 ! CO2 mass mixing ratio
REAL(KIND=JPRB)   ,INTENT(IN)    :: POZN(KLON,KLEV) ! O3 mass mixing ratio
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLFR(KLON,KLEV)

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMIT(KLON) ! Surface LW emissivity
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUX(KLON,2,KLEV+1) ! LW total sky flux (1=up, 2=down)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUC(KLON,2,KLEV+1) ! LW clear sky flux (1=up, 2=down)

!-- McICA ----------
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDF(KLON,KCOLS,KLEV)    ! Cloud fraction
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAUCLD(KLON,KLEV,KCOLS)  ! Cloud optical depth

REAL(KIND=JPRB) :: ZCLDFRAC(KCOLS,JPLAY)   ! Cloud fraction
REAL(KIND=JPRB) :: ZTAUCLD(JPLAY,KCOLS)    ! Spectral optical thickness
!-- McICA ----------

REAL(KIND=JPRB) :: ZABSS1 (JPGPT*JPLAY)
REAL(KIND=JPRB) :: ZATR1  (JPGPT,JPLAY)
EQUIVALENCE (ZABSS1(1), ZATR1(1,1))

REAL(KIND=JPRB) :: ZOD    (JPGPT,JPLAY)

REAL(KIND=JPRB) :: ZTAUSF1(JPGPT*JPLAY)
REAL(KIND=JPRB) :: ZTF1   (JPGPT,JPLAY)
EQUIVALENCE (ZTAUSF1(1),ZTF1(1,1))

REAL(KIND=JPRB) :: ZCOLDRY(JPLAY)
REAL(KIND=JPRB) :: ZWKL(JPINPX,JPLAY)

REAL(KIND=JPRB) :: ZWX(JPXSEC,JPLAY)         ! Amount of trace gases

REAL(KIND=JPRB) :: ZTOTDFLUC(0:JPLAY)
REAL(KIND=JPRB) :: ZTOTDFLUX(0:JPLAY)
REAL(KIND=JPRB) :: ZTOTUFLUC(0:JPLAY)
REAL(KIND=JPRB) :: ZTOTUFLUX(0:JPLAY)

INTEGER(KIND=JPIM) :: JL, JK
INTEGER(KIND=JPIM) :: ISTART
INTEGER(KIND=JPIM) :: IEND

REAL(KIND=JPRB) :: ZFLUXFAC, ZHEATFAC, ZPI, ZEPSEC

!- from AER
REAL(KIND=JPRB) :: ZTAUAERL(JPLAY,JPBAND)

!- from INTFAC      
REAL(KIND=JPRB) :: ZFAC00(JPLAY)
REAL(KIND=JPRB) :: ZFAC01(JPLAY)
REAL(KIND=JPRB) :: ZFAC10(JPLAY)
REAL(KIND=JPRB) :: ZFAC11(JPLAY)
REAL(KIND=JPRB) :: ZFORFAC(JPLAY)

!- from INTIND
INTEGER(KIND=JPIM) :: JP(JPLAY)
INTEGER(KIND=JPIM) :: JT(JPLAY)
INTEGER(KIND=JPIM) :: JT1(JPLAY)

!- from PRECISE             
REAL(KIND=JPRB) :: ZONEMINUS

!- from PROFDATA             
REAL(KIND=JPRB) :: ZCOLH2O(JPLAY)
REAL(KIND=JPRB) :: ZCOLCO2(JPLAY)
REAL(KIND=JPRB) :: ZCOLO3 (JPLAY)
REAL(KIND=JPRB) :: ZCOLN2O(JPLAY)
REAL(KIND=JPRB) :: ZCOLCH4(JPLAY)
REAL(KIND=JPRB) :: ZCOLO2 (JPLAY)
REAL(KIND=JPRB) :: ZCO2MULT(JPLAY)
INTEGER(KIND=JPIM) :: ILAYTROP
INTEGER(KIND=JPIM) :: ILAYSWTCH
INTEGER(KIND=JPIM) :: ILAYLOW

!- from PROFILE             
REAL(KIND=JPRB) :: ZPAVEL(JPLAY)
REAL(KIND=JPRB) :: ZTAVEL(JPLAY)
REAL(KIND=JPRB) :: ZPZ(0:JPLAY)
REAL(KIND=JPRB) :: ZTZ(0:JPLAY)
REAL(KIND=JPRB) :: ZTBOUND

!- from SELF             
REAL(KIND=JPRB) :: ZSELFFAC(JPLAY)
REAL(KIND=JPRB) :: ZSELFFRAC(JPLAY)
INTEGER(KIND=JPIM) :: INDSELF(JPLAY)

!- from SP             
REAL(KIND=JPRB) :: ZPFRAC(JPGPT,JPLAY)

!- from SURFACE             
REAL(KIND=JPRB) :: ZSEMISS(JPBAND)
REAL(KIND=JPRB) :: ZSEMISLW
INTEGER(KIND=JPIM) :: IREFLECT

LOGICAL            :: LLPRINT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rrtm_ecrt_140gp_mcica.intfb.h"
#include "rrtm_gasabs1a_140gp.intfb.h"
#include "rrtm_rtrn1a_140gp_mcica.intfb.h"
#include "rrtm_setcoef_140gp.intfb.h"

!     HEATFAC is the factor by which one must multiply delta-flux/ 
!     delta-pressure, with flux in w/m-2 and pressure in mbar, to get 
!     the heating rate in units of degrees/day.  It is equal to 
!           (g)x(#sec/day)x(1e-5)/(specific heat of air at const. p)
!        =  (9.8066)(86400)(1e-5)/(1.004)

IF (LHOOK) CALL DR_HOOK('RRTM_RRTM_140GP_MCICA',0,ZHOOK_HANDLE)

ZEPSEC = 1.E-06_JPRB
ZONEMINUS = 1.0_JPRB - ZEPSEC
ZPI = 2.0_JPRB*ASIN(1.0_JPRB)
ZFLUXFAC = ZPI * 2.E+4
ZHEATFAC = 8.4391_JPRB

! *** mji ***

! For use with ECRT, this loop is over atmospheres (or longitudes)
LLPRINT=.TRUE.

DO JL = kidia,kfdia

!  do jk=1,klev
!    print 9901,jk,pt(JL,JK),pq(JL,JK),pozn(JL,JK),pcldf(JL,JK,1),ptaucld(JL,JK,1)
!  enddo

! *** mji ***
!- Prepare atmospheric profile from ECRT for use in RRTM, and define
!  other RRTM input parameters.  Arrays are passed back through the
!  existing RRTM commons and arrays.

  CALL RRTM_ECRT_140GP_MCICA &
   &( JL, klon , klev, KCOLS , &
   &  paer , paph , pap , &
   &  pts  , pth  , pt  , &
   &  PEMIS, PEMIW, &
   &  pq   , pcco2, pozn, pcldf, ptaucld, &
   &  ZCLDFRAC, ZTAUCLD, ZCOLDRY, ZWKL, ZWX, &
   &  ZTAUAERL, ZPAVEL , ZTAVEL , ZPZ , ZTZ, ZTBOUND, ZSEMISS, IREFLECT)  

  ISTART = 1
  IEND   = 16

!  Calculate information needed by the radiative transfer routine
!  that is specific to this atmosphere, especially some of the 
!  coefficients and indices needed to compute the optical depths
!  by interpolating data from stored reference atmospheres. 

  CALL RRTM_SETCOEF_140GP &
   &( KLEV   , ZCOLDRY  , ZWKL , &
   &  ZFAC00 , ZFAC01   , ZFAC10 , ZFAC11 , ZFORFAC, JP, JT, JT1 , &
   &  ZCOLH2O, ZCOLCO2  , ZCOLO3 , ZCOLN2O, ZCOLCH4, ZCOLO2  , ZCO2MULT , &
   &  ILAYTROP,ILAYSWTCH, ILAYLOW, ZPAVEL , ZTAVEL , ZSELFFAC, ZSELFFRAC, INDSELF)  

  CALL RRTM_GASABS1A_140GP &
   &( KLEV, ZATR1, ZOD, ZTF1, ZCOLDRY, ZWX ,&
   &  ZTAUAERL, ZFAC00 , ZFAC01, ZFAC10 , ZFAC11 , ZFORFAC, JP, JT, JT1, ZONEMINUS ,&
   &  ZCOLH2O , ZCOLCO2, ZCOLO3, ZCOLN2O, ZCOLCH4, ZCOLO2 , ZCO2MULT ,&
   &  ILAYTROP, ILAYSWTCH,ILAYLOW, ZSELFFAC, ZSELFFRAC, INDSELF, ZPFRAC )  

!- Call the radiative transfer routine.

!  Clear and cloudy parts of column are treated together in RTRN.

!  print 9901,JL,ZTBOUND

  CALL RRTM_RTRN1A_140GP_MCICA &
   &( KLEV, ISTART, IEND, KCOLS ,& 
   &  ZCLDFRAC, ZTAUCLD, ZABSS1 ,&
   &  ZOD , ZTAUSF1 , &
   &  ZTOTDFLUC, ZTOTDFLUX, ZTOTUFLUC, ZTOTUFLUX ,&
   &  ZTAVEL, ZPZ, ZTZ, ZTBOUND, ZPFRAC, ZSEMISS, ZSEMISLW )  

! ***   Pass clear sky and total sky up and down flux profiles to ECRT
!       output arrays (zflux, zfluc). Array indexing from bottom to top 
!       is preserved for ECRT.
!       Invert down flux arrays for consistency with ECRT sign conventions.

  pemit(JL) = ZSEMISLW
  DO JK = 0, KLEV
    pfluc(JL,1,JK+1) =  ZTOTUFLUC(JK)*ZFLUXFAC
    pfluc(JL,2,JK+1) = -ZTOTDFLUC(JK)*ZFLUXFAC
    pflux(JL,1,JK+1) =  ZTOTUFLUX(JK)*ZFLUXFAC
    pflux(JL,2,JK+1) = -ZTOTDFLUX(JK)*ZFLUXFAC
  ENDDO
ENDDO

9901 format(1x,'rrtm:',I4,12E12.5)

!------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RRTM_RRTM_140GP_MCICA',1,ZHOOK_HANDLE)
END SUBROUTINE RRTM_RRTM_140GP_MCICA
