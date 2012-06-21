SUBROUTINE SURFRAD    (KDD,KMM,KMON,KSECO &
                    &, KIDIA,KFDIA,KLON,KTILES,KSW &
                    &, LDNH &
                    &, PALBF &
                    &, PALUVP,PALUVD,PALNIP,PALNID &
                    &, PASN,PMU0,PTS,PWND,PWS1,KSOTY,PFRTI &
                    &, PALBD,PALBP,PALB,PEMIR,PEMIW,PEMIT &
                    &, PALBTI,PCCNL,PCCNO)

!**** *SURFRAD - COMPUTES RADIATIVE PROPERTIES OF SURFACE

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *SURFRAD* FROM *CALLPAR*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDD,KMM : final date
! KMON   : length of the 12 months
! KSECO  : Number of seconds since 00 UTC on the initial day of the forecast
! LDNH   : LOGICAL  : .TRUE. FOR Northern Hemisphere
! PALBF  : REAL     : FIXED BACKGROUND SURFACE SHORTWAVE ALBEDO
! PALUVP : REAL     : MODIS UV-VIS PARALLEL (DIRECT) ALBEDO
! PALUVD : REAL     : MODIS UV-VIS DIFFUSE ALBEDO
! PALNIP : REAL     : MODIS N-IR PARALLEL (DIFFUSE) ALBEDO
! PALNID : REAL     : MODIS N-IR DIFFUSE ALBEDO
! PASN   : REAL     : ALBEDO OF EXPOSED SNOW (TYPE 5)
! PMU0   : REAL     : COSINE OF SOLAR ZENITH ANGLE
! PTS    : REAL     : SURFACE TEMPERATURE
! PWND   : REAL     : WIND INTENSITY AT LOWEST LEVEL
! PWS1   : REAL     : TOP LAYER SOIL MOISTURE CONTENT
! KSOTY  : INTEGER  : SOIL TYPE                           (1-6)
! PFRTI  : REAL     : TILE FRACTIONS                      (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL

!     ==== OUTPUTS ===
! PALBD  : REAL     : SURFACE ALBEDO FOR DIFFUSE RADIATION
! PALBP  : REAL     : SURFACE ALBEDO FOR PARALLEL RADIATION
! PALB   : REAL     : AVERAGE SW ALBEDO (DIAGNOSTIC ONLY)
! PEMIR  : REAL     : SURFACE LONGWAVE EMISSIVITY OUTSIDE WINDOW
! PEMIW  : REAL     : SURFACE LONGWAVE WINDOW EMISSIVITY
! PEMIT  : REAL     : SURFACE LONGWAVE EMISSIVITY
! PALBTI : REAL     : BROADBAND ALBEDO FOR TILE FRACTIONS
! PCCNL  : REAL     : CCN CONCENTRATION OVER LAND
! PCCNO  : REAL     : CCN CONCENTRATION OVER OCEAN

!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     J.-J. MORCRETTE  E.C.M.W.F.    91/03/15

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE  ECMWF 94/11/15  DIRECT/DIFFUSE ALBEDOS
!     J.-J. MORCRETTE 96/06/07  moisture dep. emissiv. / spectral alb.  
!     PJANSSEN/JJMORCRETTE ECMWF     96/11/07  WIND DEPENDENT SEA ALBEDO
!     PViterbo         ECMWF 99/03/03  Albedo for tile fractions
!     J.-J. Morcrette ECMWF 00/10/24 Spectral albedo for all surfaces
!     JJMorcrette     01-10-08  CCNs concentration over ocean
!     JJMorcrette     06-05-15 MODIS albedo
!     G. Balsamo      03-07-2006  Add soil type
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB


IMPLICIT NONE

! Declaration of arguments

INTEGER(KIND=JPIM)          , INTENT(IN)  :: KDD
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KMM
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KMON(:)
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KSECO
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KIDIA
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KSW
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KLON
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KTILES
INTEGER(KIND=JPIM)          , INTENT(IN)  :: KSOTY(:)

REAL(KIND=JPRB),    INTENT(IN)  :: PALBF(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PALUVP(:),PALUVD(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PALNIP(:),PALNID(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PASN(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PMU0(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PTS(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PWND(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PWS1(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PFRTI(:,:)

LOGICAL,   INTENT(IN)  :: LDNH(:)

REAL(KIND=JPRB),    INTENT(OUT) :: PALBD(:,:)
REAL(KIND=JPRB),    INTENT(OUT) :: PALBP(:,:)
REAL(KIND=JPRB),    INTENT(OUT) :: PALBTI(:,:)
REAL(KIND=JPRB),    INTENT(OUT) :: PALB(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PEMIR(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PEMIW(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PEMIT(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PCCNL(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PCCNO(:)


!     ------------------------------------------------------------------

END SUBROUTINE SURFRAD
