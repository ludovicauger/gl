!     #######################################################
      SUBROUTINE ATM2SX_ENV(HINMODEL,KYPROC,KGPTOT,KPRCIDS,KTAG,KDLUXG,KDGUXG,KEXTI,KEXTJ,KGPGLO,KYEAR,KMONTH,KDAY,KTIME,KLUOUT)
      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *ATM2SX_ENV* - routine to send a a field from an atmospheric model to SURFEX
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005 
!!      Y.Seity     08/2006 Correction for NEC prepsurfex (pbs len/=6)
!!      A.Alias     06/2007 Addition of KGPGLO(YNAME=NGPGLO) for a Gaussian Grid (ARPEGE)
!!      Y.Seity     04/2010 call add_forecast_to_date
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODI_GET_LUOUT
USE MODD_IO_SURF_ARO, ONLY : NLUOUT 
USE MODI_ADD_FORECAST_TO_DATE_SURF
USE MODI_ABOR1_SFX

!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6), OPTIONAL,   INTENT(IN)   :: HINMODEL     ! Name of calling model
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KYPROC        ! Proc number
INTEGER(KIND=JPIM),DIMENSION(:), OPTIONAL,            INTENT(IN)   :: KGPTOT       !
INTEGER(KIND=JPIM),DIMENSION(:), OPTIONAL,            INTENT(IN)   :: KPRCIDS      !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KTAG      !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KDLUXG       !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KDGUXG       !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KEXTI        !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KEXTJ        !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KGPGLO       ! Number of points of teh GAUSSian GRID
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KYEAR        !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KMONTH       !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KDAY         !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KTIME        !
INTEGER(KIND=JPIM), OPTIONAL,            INTENT(IN)   :: KLUOUT       !
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER                                    :: ILUOUT   ! Logical unit of output listing
INTEGER                                    :: IRET     ! Error code response
INTEGER                                    :: IYEAR, IMONTH, IDAY
REAL                                       :: ZSEC
CHARACTER(LEN=6)                           :: YNAME

#include "put_bufc0.h"
#include "put_bufn0.h"
#include "put_bufn1.h"
#include "put_bufx0.h"
#include "put_bufx1.h"
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ATM2SX_ENV',0,ZHOOK_HANDLE)
IF (PRESENT(KYEAR).AND.PRESENT(KMONTH).AND.PRESENT(KDAY)&
                                      &.AND.PRESENT(KTIME)) THEN
  ! correction for changing date if KTIME > 86400
  IYEAR=KYEAR
  IMONTH=KMONTH
  IDAY=KDAY
  ZSEC=REAL(KTIME)
  CALL ADD_FORECAST_TO_DATE_SURF(IYEAR,IMONTH,IDAY,ZSEC)
ENDIF
IF ( PRESENT(KLUOUT) ) THEN
   ILUOUT = KLUOUT
   NLUOUT = KLUOUT
ELSE
   YNAME='AROME '
   CALL GET_LUOUT(YNAME,ILUOUT)
   IF ( ILUOUT <= 0 ) CALL ABOR1_SFX(' COULD NOT GET ILUOUT IN ATM2SX_ENV ')
ENDIF
!
IF( PRESENT (HINMODEL) ) THEN
   YNAME='INMODE'
   CALL PUT_BUFC0(YNAME,HINMODEL,6,IRET)
ELSE
   YNAME='INMODE'
   CALL PUT_BUFC0(YNAME,'ALADIN',6,IRET)
ENDIF
!
!
IF( PRESENT (KYPROC) ) THEN
   YNAME='MYPROC'
   CALL PUT_BUFN0(YNAME,KYPROC,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KGPTOT) ) THEN
WRITE(ILUOUT,*) 'KGPTOT=',KGPTOT
   YNAME='NPROC '
   CALL PUT_BUFN0(YNAME,SIZE(KGPTOT),IRET)
!
   YNAME='NGPTOT'
   CALL PUT_BUFN1(YNAME,SIZE(KGPTOT),KGPTOT,IRET)
   YNAME='NNI   '
   CALL PUT_BUFN0(YNAME,KGPTOT(KYPROC),IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
END IF
!
IF( PRESENT (KPRCIDS) ) THEN
   YNAME='NPRCID'
   CALL PUT_BUFN1(YNAME,SIZE(KPRCIDS),KPRCIDS,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
END IF
!
IF( PRESENT (KTAG) ) THEN
   YNAME='NTAG  '
   CALL PUT_BUFN0(YNAME,KTAG,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KDLUXG) ) THEN
   YNAME='NDLUXG'
   CALL PUT_BUFN0(YNAME,KDLUXG,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KDGUXG) ) THEN
   YNAME='NDGUXG'
   CALL PUT_BUFN0(YNAME,KDGUXG,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KEXTI) ) THEN
   YNAME='NEXTI '
   CALL PUT_BUFN0(YNAME,KEXTI,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KEXTJ) ) THEN
   YNAME='NEXTJ '
   CALL PUT_BUFN0(YNAME,KEXTJ,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KGPGLO) ) THEN
   YNAME='NGPGLO'
   CALL PUT_BUFN0(YNAME,KGPGLO,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KYEAR) ) THEN
   YNAME='YEAR  '
   CALL PUT_BUFN0(YNAME,IYEAR,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KMONTH) ) THEN
   YNAME='MONTH '
   CALL PUT_BUFN0(YNAME,IMONTH,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KDAY) ) THEN
   YNAME='DAY   '
   CALL PUT_BUFN0(YNAME,IDAY,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
IF( PRESENT (KTIME) ) THEN
   YNAME='TIME  '
   CALL PUT_BUFX0(YNAME,ZSEC,IRET)
!
   IF (IRET /=0) THEN
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'ERROR'
      WRITE(ILUOUT,*) '-------'
      WRITE(ILUOUT,*) ' '
      WRITE(ILUOUT,*) 'error when buffering article', YNAME,' IRET=',IRET
      WRITE(ILUOUT,*) ' '
      CALL ABOR1_SFX('error when buffering article')
   ENDIF
!
ENDIF
!
!
!
IF (LHOOK) CALL DR_HOOK('ATM2SX_ENV',1,ZHOOK_HANDLE)
END SUBROUTINE ATM2SX_ENV
