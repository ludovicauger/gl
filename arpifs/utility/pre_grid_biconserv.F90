SUBROUTINE PRE_GRID_BICONSERV(KGPOUT,KLATS,KLONS,PLATS, &
                            & PDELPIN,PDELPOUT,PSPSP,PGPSP,PGPSPG)

!     Purpose.
!     --------
!       Compute pressure fields needed for conserving interpolation.

!     Arguments.
!     ----------
!       KGPOUT  : Number of points at output resolution
!       KLATS   : 
!       KLONS   : 
!       PLATS   : 
!       PSPSP   : LnPs spectral field            (PSPSP or PGPSP or PGPSPG required)
!       PGPSP   : LnPs GP field in NPROMA blocks (PSPSP or PGPSP or PGPSPG required)
!       PGPSPG  : LnPs GP global field NGPTOTG size (PSPSP or PGPSP or PGPSPG required)
!       PDELPIN : delta pressure at input  res. (for conserving 3D interp)
!       PDELPOUT: delta pressure at output res. (for conserving 3D interp)

!     Author.
!     -------
!       Y. Tremolet (from E.Holm and L.Isaksen code)

!     Modifications.
!     --------------
!       Original : 26-Jan-2005
! ----------------------------------------------------------------------

USE PARKIND1,ONLY: JPIM, JPRB
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMCT0, ONLY : NINTERPTRAJORDER, NINTERPTRAJLIMIT
USE YOMGEM, ONLY : VAH, VBH, VC, VDELB, NLOENG, NGPTOTG, NGPTOT
USE YOMDIM, ONLY : NDGLG, NFLEVG, NPROMA, NGPBLKS, NSPEC2
USE YOMLEG, ONLY : RLATIG

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KGPOUT
INTEGER(KIND=JPIM), INTENT(IN) :: KLATS
INTEGER(KIND=JPIM), INTENT(IN) :: KLONS(NDGLG)
REAL(KIND=JPRB), INTENT(IN)    :: PLATS(NDGLG)
REAL(KIND=JPRB), INTENT(OUT)   :: PDELPIN(NGPTOTG,NFLEVG)
REAL(KIND=JPRB), INTENT(OUT)   :: PDELPOUT(KGPOUT,NFLEVG)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PSPSP(NSPEC2)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PGPSP(NPROMA,NGPBLKS)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PGPSPG(NGPTOTG)

INTEGER(KIND=JPIM) :: JKGLO,ICOL,IGEND,jj,jg,jb,iend
REAL(KIND=JPRB) :: zpressin(NGPTOTG,1), zpressout(KGPOUT)
REAL(KIND=JPRB) :: ZPRESSLOC(NGPTOT)
REAL(KIND=JPRB) :: ZPRESH(NPROMA,0:NFLEVG), ZDELP(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUM1(NPROMA,NFLEVG), ZDUM2(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUM3(NPROMA,NFLEVG), ZDUM4(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUM5(NPROMA,NFLEVG), ZDUM6(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gathergpf.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"
#include "speree.intfb.h"
#include "grid_biconserv.intfb.h"
! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PRE_GRID_BICONSERV',0,ZHOOK_HANDLE)

IF (.NOT. (PRESENT(PSPSP).OR.PRESENT(PGPSP).OR.PRESENT(PGPSPG))) &
  & CALL ABOR1('PRE_GRID_BICONSERV: PSPSP, PGPSP or PGPSPG required')

! Surface pressure at both input (size=NGPTOTG) and output (size=KGPOUT)
! resolution is required for conserving interpolation method, 
! so these fields are distributed from the io processor
! to all other processors.
! It is assumed that input and output has the same vertical level
! definitions, i.e. VAH and VBH are the same in the two GPPREH calls.

! HR pressure in grid point space required for conserving interpolation of
! 3D fields.


IF (PRESENT(PGPSPG)) THEN
  ZPRESSIN(:,1)=EXP(PGPSPG(:))
ELSE
  ! Transform HR lnPs to local gridpoint space
  ! and convert from ln(ps) to ps.
  IF (PRESENT(PSPSP)) THEN
    CALL SPEREE(1,1,PSPSP,ZPRESSLOC)
    ZPRESSLOC(:)=EXP(ZPRESSLOC(:))
  ELSEIF (PRESENT(PGPSP)) THEN
    jg=0
    DO jb=1,NGPBLKS
      iend=MIN(NPROMA,NGPTOT-NPROMA*(jb-1))
      DO jj=1,iend
        jg=jg+1
        ZPRESSLOC(jg)=EXP(PGPSP(jj,jb))
      ENDDO
    ENDDO
  ENDIF
  ! Gather local grid point sections to a global field
  ! and distribute to all processors
  CALL GATHERGPF(ZPRESSLOC,ZPRESSIN,1,-1)
ENDIF

CALL GRID_BICONSERV(NDGLG,NLOENG(1:NDGLG),RLATIG(1:NDGLG),&
 & NGPTOTG,KLATS,KLONS,PLATS,KGPOUT,ZPRESSIN(:,1),ZPRESSOUT,&
 & NINTERPTRAJORDER,NINTERPTRAJLIMIT)

! The interpolation of 3D fields requires ps at both input and
! output resolution. The trajectory field written out has to
! be ln(ps)
  
DO JKGLO=1,NGPTOTG,NPROMA
  ICOL=MIN(NPROMA,NGPTOTG-JKGLO+1)
  IGEND=JKGLO+ICOL-1
  ZPRESH(1:ICOL,NFLEVG)=ZPRESSIN(JKGLO:IGEND,1)
       ! Computation of half level pressures
  CALL GPPREH(NPROMA,1,ICOL,NFLEVG,VAH,VBH,ZPRESH)
       ! Computation of delta pressure values 
  CALL GPXYB(NPROMA,1,ICOL,NFLEVG,VDELB,VC,ZPRESH,&
   & ZDELP,ZDUM1,ZDUM2,ZDUM3,ZDUM4,ZDUM5,ZDUM6)
  PDELPIN(JKGLO:IGEND,:)=ZDELP(1:ICOL,:)
ENDDO
  
DO JKGLO=1,KGPOUT,NPROMA
  ICOL=MIN(NPROMA,KGPOUT-JKGLO+1)
  IGEND=JKGLO+ICOL-1
  ZPRESH(1:ICOL,NFLEVG)=ZPRESSOUT(JKGLO:IGEND)
       ! Computation of half level pressures
  CALL GPPREH(NPROMA,1,ICOL,NFLEVG,VAH,VBH,ZPRESH)
       ! Computation of delta pressure values 
  CALL GPXYB(NPROMA,1,ICOL,NFLEVG,VDELB,VC,ZPRESH,&
   & ZDELP,ZDUM1,ZDUM2,ZDUM3,ZDUM4,ZDUM5,ZDUM6)
  PDELPOUT(JKGLO:IGEND,:)=ZDELP(1:ICOL,:)
ENDDO

IF (LHOOK) CALL DR_HOOK('PRE_GRID_BICONSERV',1,ZHOOK_HANDLE)
END SUBROUTINE PRE_GRID_BICONSERV
