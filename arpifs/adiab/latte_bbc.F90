SUBROUTINE LATTE_BBC( &
                 ! --- INPUT --------------------------------------------------
                 & CDCONF &
                 &,KPROMNH,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,PDTS2,PXI,KSTEP,PESGP,PESGM &
                 &,PDBBC,PDPHI,PGWS,PGWST9 &
                 ! --- INPUT/OUTPUT -------------------------------------------
                 &,PDBBCT9,PDPHIT9,PCDBBCT9,PCDPHIT9 &
                 ! --- OUTPUT -------------------------------------------------
                 &,PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1 &
                 ! --- INPUT-TEST ---------------------------------------------
                 &,CDLOCK)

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
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMCT0  , ONLY : LTWOTL   ,LPC_FULL ,LPC_NESC ,LFULLIMP
USE YOMDYNA , ONLY : LGWADV
USE YOMDYN  , ONLY : LSETTLS

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)   :: KPROMNH
INTEGER_M,INTENT(IN)   :: KSTART
INTEGER_M,INTENT(IN)   :: KPROF
INTEGER_M,INTENT(IN)   :: KFLEV
INTEGER_M,INTENT(IN)   :: KFLSA
INTEGER_M,INTENT(IN)   :: KFLEN
REAL_B,INTENT(IN)      :: PDTS2
REAL_B,INTENT(IN)      :: PXI
INTEGER_M,INTENT(IN)   :: KSTEP
REAL_B,INTENT(IN)      :: PESGP
REAL_B,INTENT(IN)      :: PESGM
REAL_B,INTENT(IN)      :: PDBBC(KPROMNH)
REAL_B,INTENT(IN)      :: PDPHI(KPROMNH,KFLEV)
REAL_B,INTENT(IN)      :: PGWS(KPROMNH)
REAL_B,INTENT(IN)      :: PGWST9(KPROMNH)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)   :: PDBBCT9(KPROMNH)
REAL_B,INTENT(INOUT)   :: PDPHIT9(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT)   :: PCDBBCT9(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT)   :: PCDPHIT9(KPROMNH,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT)     :: PDBBCL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(OUT)     :: PDPHIL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(OUT)     :: PGWSL9(KPROMNH)
REAL_B,INTENT(OUT)     :: PDBBCT1(KPROMNH)
REAL_B,INTENT(OUT)     :: PDPHIT1(KPROMNH)

! * INPUT-TEST:
CHARACTER*9,INTENT(IN) :: CDLOCK

!     -------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B , ALLOCATABLE ::  ZDBBCT9(:,:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLCT

! * LOCAL REAL SCALARS:
!     -------------------------------------------------------
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
REAL_B :: ZXIGM, ZXIGP
!     -------------------------------------------------------

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTE_BBC') CALL ABOR1('LATTE_BBC: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.   Preliminary initializations and allocations.

LLCT =(LFULLIMP.AND.CDCONF.EQ.'T').OR.(LPC_FULL.AND.CDCONF.EQ.'S') ! corrector step

IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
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
         & -_HALF_ * PDPHIT9(KSTART:KPROF,JLEV)
        PCDBBCT9(KSTART:KPROF,JLEV)= &
         & 1.5_JPRB * (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV)) &
         & -_HALF_ * ZDBBCT9(KSTART:KPROF,JLEV)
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
         & -_HALF_ * PDPHIT9(KSTART:KPROF,KFLEV))
        PDBBCT1(KSTART:KPROF)=PESGP* &
         & (1.5_JPRB * (PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV)) &
         & -_HALF_ * ZDBBCT9(KSTART:KPROF,KFLEV))
      ENDIF
    ELSE
      IF (PXI > _ZERO_) THEN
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
          PDPHIL9(KSTART:KPROF,JLEV)=(_ONE_+PESGM)*PDPHI(KSTART:KPROF,JLEV)&
           & -PDPHIT9(KSTART:KPROF,JLEV)
          PDBBCL9(KSTART:KPROF,JLEV)=(_ONE_+PESGM)&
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
           & -_HALF_*PDPHIT9(KSTART:KPROF,JLEV))
          PDBBCL9(KSTART:KPROF,JLEV)=PESGM* &
           & (1.5_JPRB*(PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,JLEV))&
           & -_HALF_*ZDBBCT9(KSTART:KPROF,JLEV))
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
     &(PDTS2*PDBBC(KSTART:KPROF)*PDPHI(KSTART:KPROF,KFLEV))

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
  PDPHIL9(KSTART:KPROF,0)=_ZERO_
  PDPHIL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PDBBCL9(KSTART:KPROF,0)=_ZERO_
  PDBBCL9(KSTART:KPROF,KFLEV+1)=_ZERO_

ENDIF

!     ------------------------------------------------------------------

!*       3.   Deallocate arrays.

! * Deallocate aux.array for diagnostic BBC in NH:
IF( ALLOCATED( ZDBBCT9 ) ) DEALLOCATE( ZDBBCT9 )

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTE_BBC

