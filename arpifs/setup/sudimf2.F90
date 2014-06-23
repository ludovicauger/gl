SUBROUTINE SUDIMF2

!**** *SUDIMF2* - Set up number of fields dimensions part 2.

!     Purpose.
!     --------
!           Initialization of YOMDIMF, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUDIMF2*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Tomas Wilhelmsson *ECMWF* 
!      Original based on SUDIM2 : 2013-08-02 

! Modifications
! -------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NCONF, LNHDYN, LRUBC, LR3D, LR2D
USE YOM_YGFL , ONLY : YGFL
USE YOMDYNA  , ONLY : LNHX

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IFD2DD, IFD2DU, IWIND
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

ASSOCIATE(NF3D=>YRDIMF%NF3D, NS3D=>YRDIMF%NS3D, NS2D=>YRDIMF%NS2D, &
 & NS1D=>YRDIMF%NS1D, LSPT=>YRDIMF%LSPT, NFTHER=>YRDIMF%NFTHER, &
 & NFC2D=>YRDIMF%NFC2D, NPPM=>YRDIMF%NPPM, NFD2D=>YRDIMF%NFD2D, &
 & LUVDER=>YRDIMF%LUVDER, LADER=>YRDIMF%LADER, LVOR=>YRDIMF%LVOR)
IF (LHOOK) CALL DR_HOOK('SUDIMF2',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1. DEFINE SOME SWITCHES.
!        --------------------------

!     IWIND=0 allows to suppress the wind from the model working arrays
IWIND =1
IF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  IWIND =0
ENDIF

IF(LR3D .OR. ANY(SPREAD(NCONF,1,2) == (/701,901/))) THEN  
  IFD2DD=1
  IF(LRUBC) THEN
    IFD2DU=1
  ELSE
    IFD2DU=0
  ENDIF
ELSEIF(LR2D) THEN  
  IFD2DD=1
  IFD2DU=0
ELSEIF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  IFD2DD=0
  IFD2DU=0
ENDIF

NFD2D=IFD2DD+IFD2DU

!     ------------------------------------------------------------------
!*       3. Initialize the number of fields in model
!           ----------------------------------------

NFTHER=0
IF(LSPT)  NFTHER=NFTHER+1
IF(LNHDYN) THEN
  NFTHER=NFTHER+2
  ! Add X term among NFTHER
  IF(LNHX) NFTHER=NFTHER+1
ENDIF

NF3D  =2*IWIND+NFTHER+YGFL%NUMSPFLDS

IF(.NOT.LADER)THEN
  LVOR=.FALSE.
  LUVDER=.FALSE.
ENDIF

! ------------------------------------------------------------------
!*       4. Some printings.
!           ---------------

WRITE(NULOUT,'('' PRINTINGS IN SUDIMF2: NUMBER OF FIELDS '')')
WRITE(UNIT=NULOUT,FMT='('' NFTHER='',I6,'' NF3D  ='',I6,'' NFD2D ='',I6, &
 & '' NFC2D ='',I6,'' NPPM = '',I6)') NFTHER,NF3D,NFD2D,NFC2D,NPPM
WRITE(UNIT=NULOUT,FMT='('' LVOR  ='',L2,'' LADER ='',L2,'' LUVDER='',L2)') LVOR,LADER,LUVDER  

!     ------------------------------------------------------------------
!*       6. Initialize Laplace space dimensioning.
!           --------------------------------------

NS3D  =NF3D
NS2D  =NFD2D+NFC2D
NS1D  =2

WRITE(NULOUT,'('' PRINTINGS IN SUDIMF2: LAPLACE SPACE DIMENSIONING '')')
WRITE(NULOUT,'('' NS3D  ='',I6,'' NS2D  ='',I6,'' NS1D  ='',I6)')&
 & NS3D,NS2D,NS1D

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIMF2',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUDIMF2
