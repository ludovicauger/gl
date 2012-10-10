SUBROUTINE SUEMAPF(PGM,KRESOL)

!**** *SUEMAPF*  -  Setup of map factor

!     Purpose. To smooth the map factor in spectral space
!     --------

!**    INTERFACE : CALL SUEMAPF
!      ---------

!      EXTERNALS :
!      ----------

!      EXPLICIT ARGUMENTS :
!      ------------------
!        PGM : Map factor (input/output) 
!        KRESOL : spectral transforms resolution tag (input, optional)

!      REFERENCES :
!      ----------

!      AUTHOR :
!      ------
!       T. DALKILIC(TSMS)         27.08.2012 Externalized from SUEGEM2
!       R. El Khatib 05-Sep-2012 Replace advection scheme criterion by the grid
!       linearity criterion
!      ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT 
USE YOMCT0   , ONLY : LSLAG 

!      ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(INOUT)           :: PGM(:)
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)  :: KRESOL

!      ------------------------------------------------------------------
INTEGER(KIND=JPIM)                      :: ISPEC2, ISMAX, IGPTOT, IMSMAX
INTEGER(KIND=JPIM)                      :: JS, JJ, JM ,ISINF, ITRUN, I_NTRUN
INTEGER(KIND=JPIM)                      :: INSTM, INSTN, ITRUNADD, IKN, IRESOL
INTEGER(KIND=JPIM), ALLOCATABLE         :: IKNTMP(:),IKMTMP(:)
INTEGER(KIND=JPIM), ALLOCATABLE         :: IESM0(:), ICPL4M(:)
INTEGER(KIND=JPIM)                      :: IVSETSC2(1)

LOGICAL                                 :: LLINEAR
REAL(KIND=JPRB)                         :: ZEPS
REAL(KIND=JPRB)                         :: ZAVE(1), ZMIN(1), ZMAX(1)
REAL(KIND=JPRB), ALLOCATABLE            :: ZSPEC(:,:), ZREEL(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE            :: ZORIG(:,:,:)

REAL(KIND=JPRB)                         :: ZHOOK_HANDLE
!      ------------------------------------------------------------------

INTERFACE
#include "egpnorm_trans.h"
#include "etrans_inq.h"
#include "edir_trans.h"
#include "einv_trans.h"
#include "get_current.h"
END INTERFACE

#include "abor1.intfb.h"

!      ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEMAPF',0,ZHOOK_HANDLE)

!      0.Get dimensions
!      ----------------

IF(PRESENT(KRESOL)) THEN
  IRESOL=KRESOL
ELSE
  CALL GET_CURRENT(KRESOL=IRESOL)
ENDIF
CALL ETRANS_INQ(KRESOL=IRESOL,KSPEC2=ISPEC2,KSMAX=ISMAX,KGPTOT=IGPTOT,KMSMAX=IMSMAX)
IF (SIZE(PGM,1) /= IGPTOT) CALL ABOR1('SUEMAPF : ERROR SIZE(PGM) / IGPTOT')
ALLOCATE(ICPL4M(0:IMSMAX))
ALLOCATE(IESM0(0:IMSMAX))
CALL ETRANS_INQ(KRESOL=IRESOL,KESM0=IESM0,KCPL4M=ICPL4M,LDLINEAR_GRID=LLINEAR)
write(20,*) IRESOL,LLINEAR,ISMAX,IMSMAX

!      1.Original map factor
!      ---------------------

ALLOCATE(ZORIG(IGPTOT,1,1))
ZORIG(:,1,1)=PGM(:)
CALL EGPNORM_TRANS(KRESOL=IRESOL,PGP=ZORIG,KPROMA=IGPTOT,PAVE=ZAVE,PMIN=ZMIN, &
 & PMAX=ZMAX,LDAVE_ONLY=.FALSE.,KFIELDS=1)
WRITE (NULOUT,*) ' '
WRITE (NULOUT,'('' INPUT MAP FACTOR : AVE = '',E21.15, '' MIN = '',E21.15, &
 & '' MAX = '',E21.15)') ZAVE(1), ZMIN(1), ZMAX(1)
DEALLOCATE(ZORIG)

!      2.Initialisation of truncation order for map factor :
!      ---------------------------------------------------

ZEPS =1.E-10_JPRB

!* JV fix for 2d model safety
IF( ISMAX==0 )THEN
  ISINF = IMSMAX
ELSEIF( IMSMAX==0 )THEN
  ISINF = ISMAX
ELSE
  ISINF=MIN(ISMAX,IMSMAX)
ENDIF

!IF (LLINEAR) THEN
IF (LSLAG) THEN
  ! case of linear grid
  ITRUN=ISINF - 10
ELSE
  ! case of quadratic grid (higher risk of aliasing)
  ITRUN=MAX(6,INT(ISINF/4))
ENDIF

! NTRUN default:

I_NTRUN = ITRUN

!*        3. Direct transform
!         -------------------

ALLOCATE(ZSPEC(1,ISPEC2))
ALLOCATE(ZREEL(IGPTOT,1,1))
ZREEL(:,1,1)=PGM(:)
IVSETSC2=1
CALL EDIR_TRANS(KRESOL=IRESOL,PSPSC2=ZSPEC,KPROMA=IGPTOT,PGP2=ZREEL,KVSETSC2=IVSETSC2)  

!*        4. Truncation
!         -------------

IF (ISMAX > 1) THEN
  IF (I_NTRUN > ITRUN) THEN
    IF (I_NTRUN >= ISINF) THEN
      WRITE(NULOUT,*)'I_NTRUN=',I_NTRUN,' MIN(ISMAX,IMSMAX)=',ISINF
      CALL ABOR1(' I_NTRUN GREATER THAN MIN(ISMAX,IMSMAX) !')
    ELSE
      WRITE(NULOUT,*)'WARNING MAP FACTOR TRUNCATION'
      WRITE(NULOUT,*)'I_NTRUN > Ideal value, risk of aliasing!'
      WRITE(NULOUT,*)'I_NTRUN=',I_NTRUN,' Ideal value  =',ITRUN
    ENDIF
  ENDIF

  INSTM=INT(ZEPS+REAL(I_NTRUN,JPRB)*REAL(IMSMAX,JPRB)/REAL(ISINF,JPRB))
  INSTN=INT(ZEPS+REAL(I_NTRUN,JPRB)*REAL(ISMAX,JPRB)/REAL(ISINF,JPRB))

  ALLOCATE(IKNTMP(0:INSTM))
  ALLOCATE(IKMTMP(0:INSTN))

  CALL ELLIPS(INSTN,INSTM,IKNTMP,IKMTMP)
  ! DM-local treatment below, dont forget!!!
  ITRUNADD=0
  DO JM=0,INSTM
    IKN=4*(IKNTMP(JM)+1)
    IF (IESM0(JM) > 0.AND.ICPL4M(JM) > 0) THEN
      DO JJ=IESM0(JM)+IKN,IESM0(JM)+ICPL4M(JM)-1       
        ZSPEC(1,JJ)=0.0_JPRB
      ENDDO
      ITRUNADD=ITRUNADD+ICPL4M(JM)
    ENDIF
  ENDDO
  DO JS = ITRUNADD+1,ISPEC2
    ZSPEC(1,JS)=0.0_JPRB
  ENDDO

  DEALLOCATE(IKNTMP)
  DEALLOCATE(IKMTMP)

ENDIF

!*        5. Inverse transform to Grid-point space
!         -----------------------------------------

CALL EINV_TRANS(KRESOL=IRESOL,PSPSC2=ZSPEC,KPROMA=IGPTOT,PGP2=ZREEL,KVSETSC2=IVSETSC2)
PGM(:)=ZREEL(:,1,1)

CALL EGPNORM_TRANS(KRESOL=IRESOL,PGP=ZREEL,KPROMA=IGPTOT,PAVE=ZAVE,PMIN=ZMIN, &
 & PMAX=ZMAX,LDAVE_ONLY=.FALSE.,KFIELDS=1)
WRITE (NULOUT,*) ' FITTED (REDUCED TRUNCATION) MAP FACTOR '
WRITE (NULOUT,*) ' I_NTRUN = ',I_NTRUN
WRITE (NULOUT,'('' SMOOTHED MAP FACTOR : AVE = '',E21.15, '' MIN = '',E21.15, &
 & '' MAX = '',E21.15)') ZAVE(1), ZMIN(1), ZMAX(1)


! *     Deallocations

DEALLOCATE(ZREEL)
DEALLOCATE(ZSPEC)
DEALLOCATE(IESM0)
DEALLOCATE(ICPL4M)

IF (LHOOK) CALL DR_HOOK('SUEMAPF',1,ZHOOK_HANDLE)

END SUBROUTINE SUEMAPF
