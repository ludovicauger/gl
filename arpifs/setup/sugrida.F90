SUBROUTINE SUGRIDA(KFILE)

!**** *SUGRIDA*  - Initialize the gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDA(...)*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     RDGPFA - read ARPEGE field
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      MPP Group *METEO-FRANCE*
!      Original : 96-04-30 (From SUGRIDA)

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P. Marquet   : 02-07-17 add VCLIA for aerosol files
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      A. Alias     : 05-10-10 GMGEC/EAC Modifs
!      P. Marquet   : add *VCLIS for ozone forcing files 
!      M. Deque     : allows NVCLIS=1 with LOZONE=.F.
!      K. Yessad    : read surface trajectory files (LTRAJHR_SURF=T).
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      R. El Khatib : 26-Feb-2008 Bugfix
!      R. ElKhatib   24-Oct-2008 Merge YEMOP and YOMOPH, USE OPENFA
!      R. El Khatib : 23-Apr-2010 use disgrid_mod instead of disgrid
!        A. Voldoire  : Dec 2010 in LSFXLSM case, read ITM from GPARBUF
!      R. El Khatib 30-Mar-2012 fanmsg moved to the setup
!      P. Marguinaud: 11-Sep-2012 Refactor using IOGRIDA_MOD, IOFLDDESC_MOD, RDFA2GP
!                                 and SUGRIDA_FIX_TOZ
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK, ONLY: LHOOK, DR_HOOK
USE YOMLUN, ONLY: NULOUT
USE YOMGEM, ONLY: YRGEM
USE YOMCT0, ONLY: NCONF
USE YOMMP0, ONLY: MYPROC

USE IOGRIDA_MOD, ONLY : NIOGRIDACT_READ, &
                      & IOGRIDA_COUNT,   &
                      & IOGRIDA_SELECTD, &
                      & IOGRIDA_SELECTF

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFILE 

!     ------------------------------------------------------------------

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
REAL (KIND=JPRB), ALLOCATABLE :: ZBUFL (:,:)
INTEGER(KIND=JPIM) :: IFNUM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "rdfa2gp.intfb.h"
#include "sugrida_fix_toz.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('SUGRIDA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IFNUM = 0
CALL IOGRIDA_COUNT (NIOGRIDACT_READ, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZBUFL (NGPTOT, IFNUM))

  CALL IOGRIDA_SELECTD (NIOGRIDACT_READ, YLFLDSC)

  IF (NCONF == 701) CALL SUGRIDA_CHECK_C701
  
! read & distribute in local buffers
  CALL RDFA2GP (IFNUM, ZBUFL, YLFLDSC, KFILE=KFILE)

! fill model variables
  CALL IOGRIDA_SELECTF (NIOGRIDACT_READ, ZBUFL, YLFLDSC)
  
! fix irregular fields

  CALL SUGRIDA_FIX_LSM
  
  CALL SUGRIDA_FIX_SURFANALYSISMASK

  CALL SUGRIDA_FIX_TOZ (IFNUM, ZBUFL, YLFLDSC)
  
  DEALLOCATE (YLFLDSC, ZBUFL)

ENDIF 


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDA',1,ZHOOK_HANDLE)

END ASSOCIATE
CONTAINS

SUBROUTINE SUGRIDA_FIX_LSM

USE YOMCT0, ONLY : LSFXLSM
USE SURFACE_FIELDS_MIX, ONLY : YRSURF
USE YOMPARAR, ONLY : NGPAR, MLSM
USE YOMGEM, ONLY : YRGEM
USE YOMDIM, ONLY : YRDIM
USE YOMGPPB, ONLY : GPARBUF

#include "sc2rdg.intfb.h" 

REAL (KIND=JPRB), DIMENSION (:,:), ALLOCATABLE :: ZGPAR
INTEGER(KIND=JPIM) :: JSTGLO, IEND, IBL, JL, JV

REAL (KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT, &
 & NPROMA=>YRDIM%NPROMA, &
 & SD_VF=>YRSURF%SD_VF, YSD_VFD=>YRSURF%YSD_VFD, YSD_VF=>YRSURF%YSD_VF)
IF (LHOOK) CALL DR_HOOK ('SUGRIDA:SUGRIDA_FIX_LSM',0,ZHOOK_HANDLE)

IF (LSFXLSM) THEN

  DO JV = 1, YSD_VFD%NUMFLDS

    IF (YSD_VF%YVF(JV)%CNAME == 'SURFIND.TERREMER') THEN

! If LSFXLSM=.true. (then LMS=.T.), 
! land-sea mask is read from SURFEX in suphmse and stored in GPARBUF 
  
      ALLOCATE (ZGPAR (NPROMA,NGPAR))

      DO JSTGLO = 1, NGPTOT, NPROMA

        IEND = MIN (NPROMA, NGPTOT-JSTGLO+1)
        IBL  = (JSTGLO-1)/NPROMA+1

        CALL SC2RDG (GPARBUF, JSTGLO, 1 ,IEND, ZGPAR)

        DO JL = 1, IEND
          SD_VF (JL, JV, IBL) = ZGPAR (JL, MLSM)
        ENDDO   

      ENDDO   

      DEALLOCATE (ZGPAR)

    ENDIF

  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK ('SUGRIDA:SUGRIDA_FIX_LSM',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE SUGRIDA_FIX_LSM

SUBROUTINE SUGRIDA_FIX_SURFANALYSISMASK

USE YOMLUN, ONLY : NULOUT
USE YOMCT0, ONLY : LELAM
USE YOMGEM, ONLY : YRGEM
USE YOMMP0,  ONLY : MYPROC
USE YOMDIM, ONLY : YRDIM
USE SURFACE_FIELDS_MIX, ONLY : YRSURF
USE DISGRID_MOD, ONLY : DISGRID_SEND, &
                      & DISGRID_RECV

REAL (KIND=JPRB) :: ZSANMASKG (YRGEM%NGPTOTG), ZSANMASKL (YRGEM%NGPTOT)
INTEGER(KIND=JPIM) :: JSTGLO, IEND, IBL, JL, IROF, JGL, JV, JLON

REAL (KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NLOENG=>YRGEM%NLOENG, NGPTOT=>YRGEM%NGPTOT, &
 & NDGLG=>YRDIM%NDGLG, NPROMA=>YRDIM%NPROMA, NDLUXG=>YRDIM%NDLUXG, &
 & NDGUXG=>YRDIM%NDGUXG, &
 & SP_CI=>YRSURF%SP_CI, YSP_CID=>YRSURF%YSP_CID, YSP_CI=>YRSURF%YSP_CI)
IF (LHOOK) CALL DR_HOOK ('SUGRIDA:SUGRIDA_FIX_SURFANALYSISMASK',0,ZHOOK_HANDLE)

DO JV = 1, YSP_CID%NUMFLDS

  IF (YSP_CI%YCI(JV)%CNAME == 'SURFANALYSISMASK') THEN

    IF (MYPROC == 1) THEN 
    
      ZSANMASKG = 1.0_JPRB
    
      WRITE (NULOUT,'(''         changed to 1. '')')
    
      IF (LELAM) THEN
    
    ! we won't want to deal with the E-domain ALADIN in CANARI
    
        IROF = 0  
        DO JGL = 1, NDGUXG
          IROF = IROF + NDLUXG
          DO JLON = NDLUXG+1, NLOENG (JGL)
            IROF = IROF + 1
            ZSANMASKG (IROF) = 0.0_JPRB
          ENDDO   
        ENDDO
    
        DO JGL = NDGUXG+1, NDGLG
          DO JLON = 1, NLOENG(JGL)
            IROF = IROF + 1
            ZSANMASKG (IROF) = 0.0_JPRB
          ENDDO   
        ENDDO   

      ENDIF   
    
      CALL DISGRID_SEND (1, ZSANMASKG, 0, ZSANMASKL)
    
    ELSE
    
      CALL DISGRID_RECV (1, 1, ZSANMASKL, 0)
    
    ENDIF   
    
    DO JSTGLO = 1, NGPTOT, NPROMA
    
      IEND = MIN (NPROMA, NGPTOT-JSTGLO+1)
      IBL  = (JSTGLO-1)/NPROMA+1
    
      DO JL = 1, IEND
        SP_CI (JL,JV,IBL) = ZSANMASKL (JSTGLO-1+JL)
      ENDDO   
    
    ENDDO   

  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK ('SUGRIDA:SUGRIDA_FIX_SURFANALYSISMASK',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE SUGRIDA_FIX_SURFANALYSISMASK

SUBROUTINE SUGRIDA_CHECK_C701

USE YOMDAG, ONLY: NDATGU, NRESGU, NECHGU, NTYPGU
USE YOMCT0, ONLY: LINFLAT
USE YOMMP0, ONLY: NPROC, NSTRIN

#include "abor1.intfb.h"
#include "openfa.intfb.h"
#include "sumpioh.intfb.h"

CHARACTER(LEN=16)   :: CLIDEN
INTEGER (KIND=JPIM) :: IREP
LOGICAL             :: LLISIO
INTEGER(KIND=JPIM)  :: IUNTIN
INTEGER(KIND=JPIM)  :: IDATEF(11)

REAL (KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NLOENG=>YRGEM%NLOENG, NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK ('SUGRIDA:SUGRIDA_CHECK_C701',0,ZHOOK_HANDLE)

CALL SUMPIOH (NPROC, NSTRIN, LDISIO=LLISIO, KMYPROC=MYPROC)
  
IF (LLISIO) THEN

! Open file (only for nstrin procs)
  CALL OPENFA (KFILE, IUNTIN, KDATE=IDATEF)            

  CALL FALSIF (IREP, IUNTIN, CLIDEN)
  
  IF (CLIDEN(1:3) == 'CLI') THEN
    NTYPGU=2
  ELSEIF (CLIDEN(1:3) == 'ARP') THEN
    NTYPGU=3
  ELSEIF (CLIDEN(1:3) == 'EME') THEN
    NTYPGU=4
  ELSEIF (CLIDEN(1:3) == 'CEP') THEN
    NTYPGU=5
  ELSE
    NTYPGU=1
    WRITE(UNIT=NULOUT,FMT='(A45,A16)')&
     & ' TYPE D IDENTIFICATEUR NON PREVU : CLIDEN  : ',CLIDEN  
  ENDIF
  
  NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
  NRESGU=IDATEF(4)*100+IDATEF(5)
  
  IF (IDATEF(9) == 10.OR.IDATEF(9) == 0) THEN
    IF (IDATEF(7) == 0) THEN
      WRITE(UNIT=NULOUT,FMT='(A45)')&
       & ' LE GUESS EST UNE ANALYSE NON INITIALISEE    '  
      IF (.NOT.LINFLAT) THEN
        NECHGU=0
      ELSE
        NECHGU=6
      ENDIF
    ELSE
      NECHGU=IDATEF(7)
    ENDIF
  ELSEIF (IDATEF(9) == 1) THEN
    IF (IDATEF(7) /= 0) THEN
      WRITE(UNIT=NULOUT,FMT='(A45)')&
       & ' INCOHERENCE ON A UNE ANALYSE                '  
      CALL ABOR1('SUGRIDA: ABOR1 CALLED')
    ENDIF
    WRITE(UNIT=NULOUT,FMT='(A45)')&
     & ' LE GUESS EST UNE ANALYSE INITIALISEE        '  
    NECHGU=0
  ELSE
    CALL ABOR1('SUGRIDA: ABOR1 CALLED')
  ENDIF

! Close file
  CALL FAIRME (IREP, IUNTIN, 'UNKNOWN')

ENDIF

IF (LHOOK) CALL DR_HOOK ('SUGRIDA:SUGRIDA_CHECK_C701',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE SUGRIDA_CHECK_C701
  
END SUBROUTINE SUGRIDA
