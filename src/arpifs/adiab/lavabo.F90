SUBROUTINE LAVABO( &
 ! --- INPUT --------------------------------------------------
 & KPROMA,KPROMNH,KPROMVC,&
 & KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & KVLAG,KWLAG,KTLAG,KSVDLAG,KSPDLAG,&
 & LDNHDYN,&
 & LDSLPHY,LD2TLFF1,&
 & LDVERCOR,LDADVFW,&
 ! --- INPUT/OUTPUT -------------------------------------------
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PCL9,PCL9_SI,&
 & PVWVL9,PNHXL9,PSPDL9,PYL9,&
 & PRSSAL9,&
 & PUL0,PVL0,PTL0,PVWVL0,PSPDL0,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PUL9_SI,PVL9_SI,PTL9_SI,PSPDL9_SI,PSVDL9_SI,&
 ! --- INPUT-TEST ---------------------------------------------
 & CDLOCK)  

!**** *LAVABO*   Semi-Lagrangian scheme.
!                VAlues at the BOundaries: Upper and lower extrapolations.

!     Purpose.
!     --------
!          This subroutine do upper and lower extrapolations of
!          semi-lagrangian quantities for extra-levels JLEV=0
!          and JLEV=KFLEV+1.
!          Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *LAVABO(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension for NH variables.
!          KPROMVC - horizontal dim. for arrays used only if "lvercor=T".
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - last precomputed level.
!          KFLSA   - first level for dimensioning.
!          KFLEN   - last level for dimensioning.
!          KVLAG   - type of discretization of continuity equation.
!          KWLAG   - type of discretization of momentum equations.
!          KTLAG   - type of discretization of temperature equation.
!          KSVDLAG - type of discretization of vertical divergence equation.
!          KSPDLAG - type of discretization of pressure departure equation.
!          LDNHDYN - Non-hydrostatic dynamics
!          LDSLPHY - .T.: split physics tendencies
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDVERCOR- .T./.F.: thin layer hypothesis relaxed/applied.
!          LDADVFW - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                    formulation for "- 2 Omega Vec W k" Coriolis term.

!        INPUT/OUTPUT:
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9  - SL quantity for unified_treatment grid-point fields
!          PCL9    - 3D SL quantity to be interpolated at O for continuity eqn.
!          PCL9_SI - cf. PCL9, for SI terms.
!          PSPDL9  - SL quantity to be interpolated at O for "P-hat" eqn.
!          PVWVL9  - SL quantity to be interpolated at O for "vwv" eqn.
!          PNHXL9  - SL quantity to be interpolated at O for NHX term or eqn.
!          PYL9    - SL quantity to be interpolated at O for Y-term (NH).
!          PRSSAL9 - "rs/a" (if lvercor=T) or "r/a" (if (lrwsdlw.and.lrwsdlr)=T)
!                    at t-dt (3TL) ot t (2TL) to be interpolated at O.
!          PUL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PVWVL0  - second SL quantity to be
!                    interpolated (linearly) at O if KSVDLAG=3,
!                    for the "vwv" equation.
!          PSPDL0  - second SL quantity to be
!                    interpolated (linearly) at O if KSPDLAG=3,
!                    for the "P-hat" equation.
!          PURL0   - U-component of the "(a/rs)*wind" used for the
!                    research of the medium and origin points.
!          PVRL0   - V-component of the "(a/rs)*wind" used for the
!                    research of the medium and origin points.
!          PWRL0   - "etadot" used for the
!                    research of the medium and origin points.
!          PURL9   - U-component of the "(a/rs)*wind" to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL9   - V-component of the "(a/rs)*wind" to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PULP9   - additional quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PVLP9   - additional quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PTLP9   - additional quantity in T eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PGFLLP9 - additional quantity for unified_treatment grid-point
!                    fields for split physics 
!          PUL9_SI to PSVDL9_SI - additional quantities for linear terms when
!                    they should be interpolated separately.

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           None
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation Part I  Chapter 3
!                                  Part II Chapter 5 and 6

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routine
!          CPLGDY1 coded by Maurice IMBARD.

! Modifications
! -------------
!   Original : APRIL 1992.
!   Modified by K. YESSAD: NOVEMBER 1992.
!   Modified by K. YESSAD: DECEMBER 1992
!            (non interpolating vertical scheme).
!   Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                 semi-lagrangian temperature equation.
!   Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                 semi-lagrangian moisture equation.
!   Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                 semi-lagrangian momentum equations.
!   Modified in AUGUST 1995 by K. YESSAD:
!      - Accurate formulation for two-time level SL scheme.
!      - Second order uncentering for two-time level SL scheme.
!      - DO loops recoded according to F90 norms.
!   Modified 96-05-24 by R. Bubnova & M. Janousek: non-hydrostatic
!   Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!   K. YESSAD 98-05-06: new quantities PURL9 and PVRL9 if LD2TLFF1=.T..
!   K. YESSAD (July 1998): cleaning
!    - F90 writing (for more efficiency and readability).
!    - removal of options requiring an anterior point.
!   Modified 98-05-26 by E. Holm : Order of ozone changed in call
!                                 and inside routine.
!   Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!   Modified 99-08-16 by C. Temperton: removed KVINTSL (redundant) 
!   Modified 00-02-24 by M. Szczech: ozone - LDGPO3 -> LDADVO3.
!   Modified 01-06-22 by K. YESSAD:
!    - relaxation of thin layer hypothesis.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   03 - 2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   Modified 2004-Nov by F. Vana: update of YGFLC%CSLINT
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LPC_OLD
USE YOMDYNA  , ONLY : LRWSDLR  ,LRWSDLW  ,NVDVAR
USE YOMDYN   , ONLY : LSLINLC1 ,LSLINLC2 ,LSLINL
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSVDLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPDLAG 
LOGICAL           ,INTENT(IN)    :: LDNHDYN 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
LOGICAL           ,INTENT(IN)    :: LDADVFW 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9_SI(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNHXL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSSAL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL0(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL0(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PULP9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVLP9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTLP9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLLP9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9_SI(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9_SI(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9_SI(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL9_SI(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDL9_SI(KPROMA,KFLSA:KFLEN) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVABO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAVABO') CALL ABOR1('LAVABO: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              NO USE OF TOP AND BOTTOM VALUES COMPUTED IN THE PHYSICS.
!              NORMALLY THESE EXTRAPOLATED VALUES ARE ALWAYS MULTIPLIED
!              BY 0. WE PUT THEM TO 0.
!              --------------------------------------------------------

! * P[X]RL0 and P[X]RL9 for [X]=U,V,W:
PURL0(KSTART:KPROF,0)=0.0_JPRB
PVRL0(KSTART:KPROF,0)=0.0_JPRB
PWRL0(KSTART:KPROF,0)=0.0_JPRB
PURL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PVRL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PWRL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
IF (LD2TLFF1) THEN
  PURL9(KSTART:KPROF,0)=0.0_JPRB
  PVRL9(KSTART:KPROF,0)=0.0_JPRB
  PURL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVRL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF

! * P[X]L0 and P[X]L9 for [X]=U,V,T,Q,O3,L,I,A,SV:
PUL9(KSTART:KPROF,0)=0.0_JPRB
PVL9(KSTART:KPROF,0)=0.0_JPRB
PTL9(KSTART:KPROF,0)=0.0_JPRB
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%CSLINT /= 'LAITVSPCQM  ' ) THEN
    IF(YGFLC(JGFL)%LADV) PGFLL9(KSTART:KPROF,0,YGFLC(JGFL)%MP_SL1)=0.0_JPRB
  ENDIF
ENDDO

IF (KWLAG /= 2) THEN
  PUL0(KSTART:KPROF,0)=0.0_JPRB
  PVL0(KSTART:KPROF,0)=0.0_JPRB
ENDIF
IF (KTLAG /= 2) PTL0(KSTART:KPROF,0)=0.0_JPRB

PUL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PVL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PTL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%CSLINT /= 'LAITVSPCQM  ' ) THEN
    IF(YGFLC(JGFL)%LADV) &
     & PGFLL9(KSTART:KPROF,KFLEV+1,YGFLC(JGFL)%MP_SL1)=0.0_JPRB
  ENDIF
ENDDO

IF (KWLAG /= 2) THEN
  PUL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF
IF (KTLAG /= 2) PTL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB

! * P[X]L0 and P[X]L9 for [X]=SPD,VWV,NHX:
IF (LDNHDYN) THEN
  PVWVL9(KSTART:KPROF,0) = 0.0_JPRB
  PVWVL9(KSTART:KPROF,KFLEV+1) = 0.0_JPRB
  PSPDL9(KSTART:KPROF,0) = 0.0_JPRB
  PSPDL9(KSTART:KPROF,KFLEV+1) = 0.0_JPRB
  IF (NVDVAR == 4) THEN
    PNHXL9(KSTART:KPROF,0) = 0.0_JPRB
    PNHXL9(KSTART:KPROF,KFLEV+1) = 0.0_JPRB
  ENDIF
  IF (KSVDLAG /= 2) THEN
    PVWVL0(KSTART:KPROF,0) = 0.0_JPRB
    PVWVL0(KSTART:KPROF,KFLEV+1) = 0.0_JPRB
  ENDIF
  IF (KSPDLAG /= 2) THEN
    PSPDL0(KSTART:KPROF,0) = 0.0_JPRB
    PSPDL0(KSTART:KPROF,KFLEV+1) = 0.0_JPRB
  ENDIF
ENDIF

! * P[X]L0 and P[X]L9 for [X]=C (continuity equation):
IF (KVLAG == 2.OR.KVLAG == 3) THEN
  PCL9(KSTART:KPROF,0)=0.0_JPRB
  PCL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  IF (LSLINLC1.OR.LSLINLC2) PCL9_SI(KSTART:KPROF,0)=0.0_JPRB
  IF (LSLINLC1.OR.LSLINLC2) PCL9_SI(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF

! * PCY9 and PC[X]9 for [X]=U,V,T,SPD,SVD,SP:
IF(LDNHDYN.AND.LPC_OLD)THEN
  PYL9(KSTART:KPROF,0) = 0.0_JPRB
  PYL9(KSTART:KPROF,KFLEV+1) = 0.0_JPRB
ENDIF

! * P[X]LP9 for [X]=U,V,T,Q,O3,L,I,A:
IF( LDSLPHY ) THEN
  PULP9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVLP9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PTLP9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLLP9(KSTART:KPROF,KFLEV+1,JGFL)=0.0_JPRB
    ENDIF
  ENDDO
ENDIF

! * P[X]L9 for [X]=VCRSSA:
IF ((LDVERCOR.OR.(LRWSDLW.AND.LRWSDLR)).AND.LDADVFW) THEN
! * need to interpolate "rs/a" (instant t-dt or t according to "ltwotl") at O.
  PRSSAL9(KSTART:KPROF,0)=0.0_JPRB
  PRSSAL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF

! * P[X]L9_SI (GMV equations):
IF (LSLINL) THEN
  PUL9_SI(KSTART:KPROF,0)=0.0_JPRB
  PUL9_SI(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVL9_SI(KSTART:KPROF,0)=0.0_JPRB
  PVL9_SI(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PTL9_SI(KSTART:KPROF,0)=0.0_JPRB
  PTL9_SI(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PSPDL9_SI(KSTART:KPROF,0)=0.0_JPRB
  PSPDL9_SI(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PSVDL9_SI(KSTART:KPROF,0)=0.0_JPRB
  PSVDL9_SI(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF 

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVABO',1,ZHOOK_HANDLE)
END SUBROUTINE LAVABO

