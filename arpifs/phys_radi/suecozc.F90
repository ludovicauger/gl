SUBROUTINE SUECOZC(YDERAD,YDERDI,KINDAT,KMINUT)

!**** *SUECOZC* - DEFINES CLIMATOLOGICAL DISTRIBUTION OF OZONE
!                 (FORTUIN LANGEMATZ CLIMATOLOGY OF OZONE)

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *SUECOZC* FROM *UPDTIM*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===
! ROZT    :                : AMOUNT OF OZONE (KG/KG) 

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
!     J.-J. MORCRETTE  E.C.M.W.F.    95/01/25

!     MODIFICATIONS.
!     --------------
!     JJMorcrette 971117 Cy18
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     R. Elkhatib 12-10-2005 Split for faster and more robust compilation.
!     G.Mozdzynski March 2011 read constants from files
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      F. Vana  05-Mar-2015  Support for single precision
!-----------------------------------------------------------------------

USE PARKIND1  , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCST    , ONLY : RPI
USE YOERDI    , ONLY : TERDI
USE YOEOZOC   , ONLY : RSINC, ROZT, RPROC
USE YOERAD    , ONLY : TERAD
USE YOMLUN    , ONLY : RESERVE_LUN, FREE_LUN
USE YOMMP0    , ONLY : NPROC, MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE YOMTAG    , ONLY : MTAGRAD

IMPLICIT NONE

TYPE(TERAD)       ,INTENT(INOUT):: YDERAD
TYPE(TERDI)       ,INTENT(INOUT):: YDERDI
INTEGER(KIND=JPIM),INTENT(IN)    :: KINDAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMINUT 
INTEGER(KIND=JPIM) :: IULTMP

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

!*       0.2   LOCAL ARRAYS.
!              -------------

REAL(KIND=JPRB),ALLOCATABLE,SAVE :: ZOZCL(:,:,:)
REAL(KIND=JPRD),ALLOCATABLE :: ZOZCL_D(:,:,:)
REAL(KIND=JPRB),SAVE :: ZYTIME(12), ZMDAY(12)

INTEGER(KIND=JPIM) :: IDY, IM, IM1, IM2, IMN, JK, JL

REAL(KIND=JPRB) :: ZTIMI, ZXTIME, ZINCH, ZINCL, ZINCROZ
CHARACTER(LEN = 256) :: CLZZZ
CHARACTER(LEN = 256) :: CLF1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL,SAVE :: LLFIRSTCALL = .TRUE.

#include "abor1.intfb.h"
#include "fcttim.func.h"      

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECOZC',0,ZHOOK_HANDLE)
ASSOCIATE(NPERTOZ=>YDERAD%NPERTOZ, RPERTOZ=>YDERAD%RPERTOZ, &
 & RO3=>YDERDI%RO3)
IF(LLFIRSTCALL) THEN

!* Ozone climatological mixing ratio (ppmv)
!        from Langematz and Fortuin 

  ALLOCATE(ZOZCL(19,34,12))

  IF( MYPROC==1 )THEN
    ALLOCATE(ZOZCL_D(19,34,12))
    IULTMP = RESERVE_LUN()
    CALL GETENV("DATA",CLZZZ)
    IF(CLZZZ /= " ") THEN
      CLF1=TRIM(CLZZZ)//"/ifsdata/ECOZC"
      WRITE(0,*)'Reading ',TRIM(CLF1)
      OPEN(IULTMP,FILE=CLF1,FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    ELSE
      OPEN(IULTMP,FILE='ECOZC',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    ENDIF
    READ(IULTMP,ERR=1001) ZOZCL_D
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)
    ZOZCL = REAL(ZOZCL_D,JPRB)
    DEALLOCATE(ZOZCL_D)
  ENDIF
  IF( NPROC>1 )THEN
    CALL MPL_BROADCAST (ZOZCL,MTAGRAD,1,CDSTRING='SUECOZC:')
  ENDIF

  ZMDAY = (/&
   & 31._JPRB,    59.25_JPRB,  90.25_JPRB, 120.25_JPRB, 151.25_JPRB, 181.25_JPRB&
   & ,  212.25_JPRB, 243.25_JPRB, 273.25_JPRB, 304.25_JPRB, 334.25_JPRB, 365.25_JPRB&
   & /)  
  ZYTIME= (/&
   & 22320._JPRB,  64980._JPRB, 107640._JPRB, 151560._JPRB, 195480._JPRB, 239400._JPRB&
   & , 283320._JPRB, 327960._JPRB, 371880._JPRB, 415800._JPRB, 459720._JPRB, 503640._JPRB&
   & /)  
  

! PRESSURE LEVELS FOR O3 CLIMATOLOGY

  RPROC = (/&
   & 0.0_JPRB&
   & ,                    0.3_JPRB,    0.5_JPRB,    0.7_JPRB,      1.0_JPRB&
   & ,     1.5_JPRB,    2.0_JPRB,     3._JPRB,     5._JPRB,     7._JPRB,     10._JPRB&
   & ,    15._JPRB,    20._JPRB,    30._JPRB,    50._JPRB,    70._JPRB,    100._JPRB&
   & ,   150._JPRB,   200._JPRB,   300._JPRB,   500._JPRB,   700._JPRB,   1000._JPRB&
   & ,  1500._JPRB,  2000._JPRB,  3000._JPRB,  5000._JPRB,  7000._JPRB,  10000._JPRB&
   & , 15000._JPRB, 20000._JPRB, 30000._JPRB, 50000._JPRB, 70000._JPRB, 100000._JPRB&
   & , 110000._JPRB&
   & , 0.0_JPRB   ,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,     0.0_JPRB&
   & , 0.0_JPRB   ,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,     0.0_JPRB&
   & , 0.0_JPRB   ,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,     0.0_JPRB&
   & , 0.0_JPRB   ,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,    0.0_JPRB,     0.0_JPRB&
   & , 0.0_JPRB&
   & /)
  
ENDIF
!     ------------------------------------------------------------------

!*         1.     TIME INDEX WITHIN OZONE CLIMATOLOGY
!                 -----------------------------------

IDY=NDD(KINDAT)-1
IMN=NMM(KINDAT)
IF (IMN == 1) THEN
  ZXTIME=REAL(IDY,KIND(ZXTIME))*1440._JPRB + KMINUT
ELSEIF (IMN == 2) THEN
  IF(IDY == 28) IDY=IDY-1
! A DAY IN FEB. IS 28.25*24*60/28=1452.8571min LONG.
  ZXTIME=44640._JPRB+REAL(IDY,KIND(ZXTIME))*1452.8571_JPRB+KMINUT
ELSE
  ZXTIME=(ZMDAY(IMN-1)+REAL(IDY,KIND(ZXTIME)))*1440._JPRB+KMINUT
ENDIF
! 525960=MINUTES IN A SIDERAL YEAR (365.25d)
ZXTIME=MOD(ZXTIME,525960._JPRB)

IM1=0
IM2=0
IF (ZXTIME <= ZYTIME(1)) THEN
  IM1=12
  IM2=1
  ZTIMI=(ZYTIME(1)-ZXTIME)/44640._JPRB
ELSEIF(ZXTIME > ZYTIME(12)) THEN
  IM1=12
  IM2=1
  ZTIMI=(548280._JPRB-ZXTIME)/44640._JPRB
! 548280.=(365.25d + 15.5d)*24*60
ELSE
  DO IM=1,11
    IF (ZXTIME > ZYTIME(IM) .AND. ZXTIME <= ZYTIME(IM+1)) THEN
      IM1=IM
      IM2=IM+1
      ZTIMI=(ZXTIME-ZYTIME(IM2))/(ZYTIME(IM1)-ZYTIME(IM2))
    ENDIF
  ENDDO
  IF (IM1 == 0.OR. IM2 == 0 ) THEN
    CALL ABOR1('Problem with time interpolation in suecozc!')
  ENDIF
ENDIF

!*         2.0    TIME INTERPOLATED FIELD
!                 -----------------------

!*( Field is also transformed in kg/kg! )

DO JK=1,34
  DO JL=1,19
    ROZT(JL,JK)=RO3 * (ZOZCL(JL,JK,IM2)&
     & +ZTIMI*(ZOZCL(JL,JK,IM1)-ZOZCL(JL,JK,IM2)))  
  ENDDO
ENDDO
DO JL=1,19
  ROZT(JL, 0)=0.0_JPRB
  ROZT(JL,35)=ROZT(JL,34)
ENDDO
ZINCROZ=RPERTOZ
IF (RPERTOZ /= 0.0_JPRB) THEN
  DO JL=6,14
    ZINCL=SIN( FLOAT(JL-6)/4._JPRB*RPI/2._JPRB )
!-- perturbation of Ozone climatology above tropopause (10-100 hPa)
    IF (NPERTOZ == 0) THEN
      DO JK=23,29
        ZINCH=SIN( FLOAT(JK-23)/3.0_JPRB*RPI/2.0_JPRB )
        ROZT(JL,JK)=ROZT(JL,JK) * (1.0_JPRB + ZINCROZ*ZINCL*ZINCH)
      ENDDO
!-- perturbation of Ozone climatology below tropopause (50-500 hPa)
    ELSEIF (NPERTOZ == 1) THEN
      DO JK=27,33
        ZINCH=SIN( FLOAT(JK-27)/3.0_JPRB*RPI/2.0_JPRB )
        ROZT(JL,JK)=ROZT(JL,JK) * (1.0_JPRB + ZINCROZ*ZINCL*ZINCH)
      ENDDO
    ENDIF
  ENDDO
ENDIF


!     VECTOR OF LATITUDES FOR OZONE CLIMATOLOGY:

DO JL=1,19
  RSINC(JL)=SIN((-90._JPRB+(JL-1)*10._JPRB)*RPI/180._JPRB)
ENDDO

LLFIRSTCALL = .FALSE.

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUECOZC',1,ZHOOK_HANDLE)
RETURN

1000 CONTINUE
CALL ABOR1("SUECOZC:ERROR OPENING FILE ECOZC")
1001 CONTINUE
CALL ABOR1("SUECOZC:ERROR READING FILE ECOZC")

END SUBROUTINE SUECOZC
