SUBROUTINE LATTE_BBC( &
 ! --- INPUT --------------------------------------------------
 & CDCONF,&
 & KPROMNH,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & PDTS2,PXI,KSTEP,PESGP,PESGM,&
 & PDBBC,PDPHI,PGWS,PGWST9,&
 ! --- INPUT/OUTPUT -------------------------------------------
 & PDBBCT9,PDPHIT9,PCDBBCT9,PCDPHIT9,&
 ! --- OUTPUT -------------------------------------------------
 & PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1,&
 ! --- INPUT-TEST ---------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LATTE_BBC*   Semi-Lagrangian scheme for NH model.
!                   Computation of the t and t-dt useful quantities
!                   at grid-points.
!                   Additional variables required in the NH
!                   vertical divergence variable when LRDBBC=T.

!                   --- Caution !!! ---------------------------------------
!                   Case LGWADV=T not yet coded.
!                   -------------------------------------------------------

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LATTE_BBC(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - Configuration
!          KPROMNH     - horizontal dimension of some NH working arrays.
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFLEV       - number of layers.
!          KFLSA       - lower number of layer for arrays with extra-layers.
!          KFLEN       - upper number of layer for arrays with extra-layers.
!          PDTS2       - 0.5*time step for the first time-integration step of
!                        a leap-frog scheme or all time-integration steps of
!                        a two-time level scheme; time step for the following
!                        time-integration steps of a leap-frog scheme.
!          PXI         - coeff. for "alternative averaging" in 2TL scheme.
!          KSTEP       - Number of the current time-step.
!          PESGP       - (1 + uncentering factor).
!          PESGM       - (1 - uncentering factor).
!          PDBBC       - (dgw_s/dt) at t.
!          PDPHI       - (p/mRT) at t.
!          PGWS        - (gw_s) at t (for predictor).
!          PGWST9      - (gw_s) at t (for corrector 2TL).

!        INPUT/OUTPUT:
!          PDBBCT9     - (dgw_s/dt) on layers at t-dt, or t (corrector PC).
!          PDPHIT9     - (p/mRT) at t-dt, or t (corrector PC).
!          PCDBBCT9    - ((dgw_s/dt)/pressure depth) extrapolated at t+dt/2.
!          PCDPHIT9    - (p/mRT) extrapolated at t+dt/2.

!        OUTPUT:
!          PDBBCL9     - ((dgw_s/dt)/pressure depth) to be interpolated at O.
!          PDPHIL9     - (p/mRT) to be interpolated at O.
!          PGWSL9      - (gw_S) to be interpolated at O(L).
!          PDBBCT1     - ((dgw_s/dt)/(pressure depth)_L) at F.
!          PDPHIT1     - (p/mRT)_L at F.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        P. SMOLIKOVA and K. YESSAD.

!     Modifications.
!     --------------
!        Original : AUGUST 2003.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0  , ONLY : LTWOTL   ,LPC_FULL ,LPC_NESC ,LFULLIMP
USE YOMDYNA , ONLY : LGWADV
USE YOMDYN  , ONLY : LSETTLS

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHI(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWS(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWST9(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDBBCT9(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPHIT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDBBCT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDPHIT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSL9(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCT1(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIT1(KPROMNH) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * OUTPUT:
! * INPUT-TEST:
!     -------------------------------------------------------

REAL(KIND=JPRB) , ALLOCATABLE ::  ZDBBCT9(:,:)

INTEGER(KIND=JPIM) :: JLEV

LOGICAL :: LLCT

!     -------------------------------------------------------
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
REAL(KIND=JPRB) :: ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!     -------------------------------------------------------

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LATTE_BBC',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LATTE_BBC') CALL ABOR1('LATTE_BBC: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.   Preliminary initializations and allocations.

LLCT =(LFULLIMP.AND.CDCONF == 'T').OR.(LPC_FULL.AND.CDCONF == 'S') ! corrector step

IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

! * Allocate aux.array for diagnostic BBC in NH:
IF(LTWOTL) THEN
  ALLOCATE( ZDBBCT9(KPROMNH,KFLEV) )
ENDIF

!     ------------------------------------------------------------------

!*       6.   Anhydrostatic variables equations: "d-hat".

IF (.NOT.LGWADV) THEN

!*       6.1  Diagnostic BBC in NH

  IF (LTWOTL) THEN

    ! * SL2TL:

    ! * Compute the intermediate quantity ZDBBCT9:
    IF (.NOT.LLCT.AND.(KSTEP <= 0)) THEN
      DO JLEV=1,KFLEV
        ZDBBCT9(KSTART:KPROF,JLEV)=PDTS2*PDBBC(KSTART:KPROF) &
         & *PDPHI(KSTART:KPROF,JLEV)  
      ENDDO
    ELSE
      DO JLEV=1,KFLEV
        ZDBBCT9(KSTART:KPROF,JLEV)=PDTS2*PDBBCT9(KSTART:KPROF) &
         & *PDPHIT9(KSTART:KPROF,JLEV)  
      ENDDO
    ENDIF

    ! * Save extrapolated part for corrector if needed (PCDPHIT9 and PCDBBCT9).
    IF (LPC_FULL.AND..NOT.LLCT.AND.(PXI > 0)) THEN
      DO JLEV=1,KFLEV
        PCDPHIT9(KSTART:KPROF,JLEV)= &
         & 1.5_JPRB * PDPHI(KSTART:KPROF,JLEV) &
         & -0.5_JPRB * PDPHIT9(KSTART:KPROF,JLEV)  
        PCDBBCT9(KSTART:KPROF,JLEV)= &
         & 1.5_JPRB * (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV)) &
         & -0.5_JPRB * ZDBBCT9(KSTART:KPROF,JLEV)  
      ENDDO
    ENDIF

    ! * Calculation of PDPHIT1 and PDBBCT1:
    IF (.NOT.LLCT) THEN
      IF (LSETTLS.OR.LPC_NESC.OR.(KSTEP<=0)) THEN
        PDPHIT1(KSTART:KPROF)=PESGP*PDPHI(KSTART:KPROF,KFLEV)
        PDBBCT1(KSTART:KPROF)=PESGP*&
         & (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV))  
      ELSE
        PDPHIT1(KSTART:KPROF)=PESGP* &
         & (1.5_JPRB * PDPHI(KSTART:KPROF,KFLEV) &
         & -0.5_JPRB * PDPHIT9(KSTART:KPROF,KFLEV))  
        PDBBCT1(KSTART:KPROF)=PESGP* &
         & (1.5_JPRB * (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV)) &
         & -0.5_JPRB * ZDBBCT9(KSTART:KPROF,KFLEV))  
      ENDIF
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        PDPHIT1(KSTART:KPROF)=ZXIGP*PDPHI(KSTART:KPROF,KFLEV) &
         & - PXI * PCDPHIT9(KSTART:KPROF,KFLEV)  
        PDBBCT1(KSTART:KPROF)=&
         & ZXIGP*(PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV)) &
         & - PXI * PCDBBCT9(KSTART:KPROF,KFLEV)  
      ELSE
        PDPHIT1(KSTART:KPROF)=PESGP*PDPHI(KSTART:KPROF,KFLEV)
        PDBBCT1(KSTART:KPROF)=PESGP*&
         & (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV))  
      ENDIF
    ENDIF

    ! * Calculation of PDPHIL9 and PDBBCL9:
    IF (.NOT.LLCT.AND.(KSTEP <= 0)) THEN
      DO JLEV=1,KFLEV
        PDPHIL9(KSTART:KPROF,JLEV)=PESGM*PDPHI(KSTART:KPROF,JLEV)
        PDBBCL9(KSTART:KPROF,JLEV)=PESGM*ZDBBCT9(KSTART:KPROF,JLEV)
      ENDDO
    ELSEIF (.NOT.LLCT.AND.(KSTEP > 0)) THEN
      ! nonlinear residual time t+dt/2
      IF (LSETTLS) THEN
        DO JLEV=1,KFLEV
          PDPHIL9(KSTART:KPROF,JLEV)=(1.0_JPRB+PESGM)*PDPHI(KSTART:KPROF,JLEV)&
           & -PDPHIT9(KSTART:KPROF,JLEV)  
          PDBBCL9(KSTART:KPROF,JLEV)=(1.0_JPRB+PESGM)&
           & *(PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV))&
           & -ZDBBCT9(KSTART:KPROF,JLEV)  
        ENDDO
      ELSEIF (LPC_NESC.AND.(.NOT.LSETTLS)) THEN
        DO JLEV=1,KFLEV
          PDPHIL9(KSTART:KPROF,JLEV)=PESGM*PDPHI(KSTART:KPROF,JLEV)
          PDBBCL9(KSTART:KPROF,JLEV)= &
           & PESGM*(PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV))  
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          PDPHIL9(KSTART:KPROF,JLEV)=PESGM* &
           & (1.5_JPRB*PDPHI(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*PDPHIT9(KSTART:KPROF,JLEV))  
          PDBBCL9(KSTART:KPROF,JLEV)=PESGM* &
           & (1.5_JPRB*(PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*ZDBBCT9(KSTART:KPROF,JLEV))  
        ENDDO
      ENDIF
    ELSE
      IF (PXI > 0) THEN
        DO JLEV=1,KFLEV
          PDPHIL9(KSTART:KPROF,JLEV)=ZXIGP*PDPHIT9(KSTART:KPROF,JLEV) &
           & - PXI * PCDPHIT9(KSTART:KPROF,JLEV)  
          PDBBCL9(KSTART:KPROF,JLEV)=ZXIGP*ZDBBCT9(KSTART:KPROF,JLEV) &
           & - PXI * PCDBBCT9(KSTART:KPROF,JLEV)  
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          PDPHIL9(KSTART:KPROF,JLEV)=PESGM*PDPHIT9(KSTART:KPROF,JLEV)
          PDBBCL9(KSTART:KPROF,JLEV)=PESGM*ZDBBCT9(KSTART:KPROF,JLEV)
        ENDDO
      ENDIF
    ENDIF

    ! * Calculation of PGWSL9:
    IF (LLCT) THEN
      PGWSL9(KSTART:KPROF)=PGWST9(KSTART:KPROF)
    ELSE
      PGWSL9(KSTART:KPROF)=PGWS(KSTART:KPROF)
    ENDIF

    ! * Update t-dt arrays for next time step and corrector
    !   (PDBBCT9 and PDPHIT9).
    IF (.NOT.LLCT) THEN
      PDBBCT9(KSTART:KPROF)=PDBBC(KSTART:KPROF)
      PDPHIT9(KSTART:KPROF,1:KFLEV)=PDPHI(KSTART:KPROF,1:KFLEV)
    ENDIF

  ELSE

    ! * SL3TL:
    ! * Remark: the case LLCT is not yet coded.

    ! * Calculation of PDPHIT1 and PDBBCT1:
    PDPHIT1(KSTART:KPROF)=PESGP*PDPHI(KSTART:KPROF,KFLEV)
    PDBBCT1(KSTART:KPROF)=PESGP*&
     & (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV))  

    ! * Calculation of PDPHIL9 and PDBBCL9:
    IF (.NOT.LLCT) THEN
      DO JLEV=1,KFLEV
        PDPHIL9(KSTART:KPROF,JLEV)=PESGM*PDPHI(KSTART:KPROF,JLEV)
        PDBBCL9(KSTART:KPROF,JLEV)=PESGM* &
         & (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV))  
      ENDDO
    ENDIF

    ! * Calculation of PGWSL9:
    IF (.NOT.LLCT) THEN
      PGWSL9(KSTART:KPROF)=PGWS(KSTART:KPROF)
    ENDIF

  ENDIF

  ! * Fill the jlev=kflev+1 and jlev=0 parts of PDPHIL9 and PDBBCL9 with zeros
  !   (as it is done for the other variables of "SLBUF1" in routine LAVABO).
  PDPHIL9(KSTART:KPROF,0)=0.0_JPRB
  PDPHIL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PDBBCL9(KSTART:KPROF,0)=0.0_JPRB
  PDBBCL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB

ENDIF

!     ------------------------------------------------------------------

!*       3.   Deallocate arrays.

! * Deallocate aux.array for diagnostic BBC in NH:
IF( ALLOCATED( ZDBBCT9 ) ) DEALLOCATE( ZDBBCT9 )

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTE_BBC',1,ZHOOK_HANDLE)
END SUBROUTINE LATTE_BBC

