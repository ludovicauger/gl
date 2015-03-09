SUBROUTINE SUALCOSJO

!     Purpose.
!     -------
!           Allocation of the arrays needed to store the Jo cost function
 
!     Modifications
!     -------------
!        Y.Tremolet    12-Sep-2013 Split from SUALCOS

!     N.Bormann       : 04-12-23 Move JOT allocation for LIMB obs to sulimb
!     R. El Khatib: 31-Aug-2007 Remove NVATOVV from allocations
!        Y.Tremolet    29-May-2008 Print Jo table by bins
!     A. Geer          22-Nov-2010 Event summary table 
!     A. Geer          03-Jan-2012  New obstype for all-sky satellite radiances
!     G. De Chiara     22-Feb-2012  Move JOT allocation for SCATT obs to suscat
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARDIMO  , ONLY : JPXVAR
USE YOMLUN   , ONLY : NULOUT
USE YOMCMA   , ONLY : NMXOTP
USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : LOBS, LSCREEN
USE YOMCOSJO , ONLY : JOT, NJOTTSZ, NJOTISZ, FJOS, NPRTBINS, JPST
USE YOMCOSJC , ONLY : FJCCOST, RINCLJC
USE YOMCOCTP , ONLY : CCMOOTP, CCMOCTP, MNOCTP, NSATOB, NSATEM, NLIMB, NALLSKY, NSCATT  
USE YOMNMEV  , ONLY : NODEV1
USE YOMMODERR, ONLY : N_COUPLED_WINDOWS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ICDTYP,IOBTYP,INOCTP,IDUM
INTEGER(KIND=JPIM) :: JOTP,JCTP,JOTPNEW,JCTPNEW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cmoctmap_inv.intfb.h"

!     ------------------------------------------------------------------

!*       1.       ALLOCATION OF THE COST FUNCTION
!                 -------------------------------

IF (LHOOK) CALL DR_HOOK('SUALCOSJO',0,ZHOOK_HANDLE)

!*          1.1   ALLOCATION OF OBS. COST FUNCTION

WRITE(NULOUT,'('' SUALCOSJO PRINTOUTS '')')

ALLOCATE(FJOS(NOBTOT))
WRITE(NULOUT,9) 'FJOS     ',SIZE(FJOS     ),SHAPE(FJOS     )
FJOS(:)=0.0_JPRB

!*          1.1.1 Allocation for code types, for each observation type.

IF (NPRTBINS==1.AND.N_COUPLED_WINDOWS>1) NPRTBINS=N_COUPLED_WINDOWS
write(nulout,*)'SUALCOSJO: NPRTBINS=',NPRTBINS

NJOTTSZ = 0
NJOTISZ = 2*JPXVAR+4*JPXVAR*NPRTBINS
IF (LSCREEN) NJOTISZ = NJOTISZ + JPXVAR*NODEV1+JPXVAR*JPST

JOT(:)%size=0

IF(LOBS) THEN
  JOTP=1
  DO WHILE(JOTP<=NMXOTP)
    JOTPNEW=JOTP
    IDUM=1
    CALL CMOCTMAP_INV('SQTOCODE',NULOUT,IOBTYP,ICDTYP,JOTPNEW,IDUM)
    JOT(IOBTYP)%name=CCMOOTP(IOBTYP)
    IF(.NOT.(IOBTYP == NSATEM  .OR. IOBTYP == NSATOB .OR. &
          &  IOBTYP == NALLSKY .OR. IOBTYP == NLIMB  .OR. &
          &  IOBTYP == NSCATT))THEN
      INOCTP=MNOCTP(IOBTYP)
      ALLOCATE(JOT(IOBTYP)%jost(INOCTP))
      JOT(IOBTYP)%size=INOCTP
      NJOTTSZ = NJOTTSZ + JOT(IOBTYP)%size * NJOTISZ

      JCTP=1
      DO WHILE(JCTP<=INOCTP)
        JCTPNEW=JCTP
        CALL CMOCTMAP_INV('SQTOCODE',NULOUT,IOBTYP,ICDTYP,JOTPNEW,JCTPNEW)

        write(nulout,*)'SUALCOSJO: Allocate Jo Table,JPXVAR,NPRTBINS=',JPXVAR,NPRTBINS
        ALLOCATE(JOT(IOBTYP)%jost(JCTP)%cost (JPXVAR,NPRTBINS))
        ALLOCATE(JOT(IOBTYP)%jost(JCTP)%count(JPXVAR,NPRTBINS))
        ALLOCATE(JOT(IOBTYP)%jost(JCTP)%countall(JPXVAR,NPRTBINS))
        ALLOCATE(JOT(IOBTYP)%jost(JCTP)%event1(JPXVAR,NODEV1))
        ALLOCATE(JOT(IOBTYP)%jost(JCTP)%obimpact(JPXVAR,NPRTBINS))

        JOT(IOBTYP)%jost(JCTP)%sname    = CCMOCTP(ICDTYP)
        JOT(IOBTYP)%jost(JCTP)%cost(:,:)= 0.0_JPRB
        JOT(IOBTYP)%jost(JCTP)%obserr(:)= 0.0_JPRB
        JOT(IOBTYP)%jost(JCTP)%bgerr(:) = 0.0_JPRB
        JOT(IOBTYP)%jost(JCTP)%obimpact(:,:) = 0.0_JPRB
        JOT(IOBTYP)%jost(JCTP)%count(:,:) = 0
        JOT(IOBTYP)%jost(JCTP)%countall(:,:) = 0
        JOT(IOBTYP)%jost(JCTP)%codetype = ICDTYP
        JOT(IOBTYP)%jost(JCTP)%status(:,:) = 0
        JOT(IOBTYP)%jost(JCTP)%event1(:,:) = 0
        IF(JCTPNEW==JCTP)THEN
          JCTP=JCTP+1
        ELSE
          JCTP=JCTPNEW+1
        ENDIF
      ENDDO
    ENDIF
    IF(JOTPNEW==JOTP)THEN
      JOTP=JOTP+1
    ELSE
      JOTP=JOTPNEW+1
    ENDIF
  ENDDO
ENDIF

WRITE(NULOUT,'('' END SUALCOSJO PRINTOUTS '')')
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUALCOSJO',1,ZHOOK_HANDLE)
END SUBROUTINE SUALCOSJO
