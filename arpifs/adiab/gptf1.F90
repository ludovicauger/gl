SUBROUTINE GPTF1(&
 ! --- INPUT ---------------------------------------------------------
 & KST,KEN,LDLSTEP,&
 ! --- INPUT/OUTPUT --------------------------------------------------
 & PGMV,PGMVS,PGFL,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

!**** *GPTF1* - Timefilter part 1

!     Purpose.
!     --------
!           Performs part 1 of the time-filtering for the t-dt array.
!           Applies to variables and first-order derivatives.

!           - leap-frog and ldlstep=false: px9=eps1*px9+(1-eps1-eps2)*px0
!           - leap-frog and ldlstep=true : px9=0
!           - sl2tl                      : px9=px0

!**   Interface.
!     ----------
!        *CALL* *GPTF1(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!         KST          : start of work
!         KEN          : depth of work
!         LDLSTEP      : check on the last time step.

!        INPUT/OUTPUT:
!         PGMV         : "t" and "t-dt" upper air GMV variables.
!         PGMVS        : "t" and "t-dt" surface GMV variables.
!         PGFL         : "t" and "t-dt" GFL variables.

!        INPUT-TEST:
!         CDLOCK       : contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

! Modifications
! -------------
!   Original : 92-02-01
!   Modified 94-06-20 by M.Hamrud : upper air grid-point file
!   Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!   Modified 95-03-01 by M.Hamrud (F90 re-write)
!   Modified 96-03-07 by C. Temperton (no time-filter if LTWOTL)
!   Modified 96-02-20 by L.Isaksen (Adapted for Message Passing)
!   Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!   Modified 98-01-08 by E.Holm (Included spectral ozone)
!   Modified 99-08-16 by C. Temperton (removed redundant RKROMA)
!   Modified 15-10-01 D.Salmond FULLIMP mods
!   J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 30-09-02 P.Smolikova : variable d4 in NH
!   Modified 13-11-02 K. YESSAD : cleanings + improve vectorization.
!   Modified 01-04-03 M.Hamrud : Revised data flow/GFL
!   Modified 2003-07-17 C. Fischer - psvdauxt0* come from pgmv
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   08-Jun-2004 J. Masek   NH cleaning (LVSLWBC, LFULLIMP)
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LTWOTL   ,LNHDYN   ,LPC_FULL
USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NPROMA 
USE YOMDYN   , ONLY : REPS1    ,REPS2    ,REPSM1   ,REPSM2
USE YOMDYNA  , ONLY : NVDVAR
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

USE YOMGMV

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEN 
LOGICAL           ,INTENT(IN)    :: LDLSTEP 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
CHARACTER(LEN=5)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZREST, ZRESTM
INTEGER(KIND=JPIM) :: JGFL,JL,JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPTF1',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPTF1') CALL ABOR1('GPTF1: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER (PART 1)
!           ----------------------------

IF (LTWOTL) THEN
  DO JK=1,NFLEVG
    DO JL=KST,KEN
      PGMV(JL,JK,YT9%MU)=PGMV(JL,JK,YT0%MU)
      PGMV(JL,JK,YT9%MV)=PGMV(JL,JK,YT0%MV)
    ENDDO
    IF(LPC_FULL)THEN
      DO JL=KST,KEN
        PGMV(JL,JK,YT9%MT)  = PGMV(JL,JK,YT0%MT)
        PGMV(JL,JK,YT9%MTL) = PGMV(JL,JK,YT0%MTL)
        PGMV(JL,JK,YT9%MTM) = PGMV(JL,JK,YT0%MTM)
      ENDDO
    ENDIF
    IF(LPC_FULL)THEN
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LT9) THEN
          DO JL=KST,KEN
            PGFL(JL,JK,YGFLC(JGFL)%MP9) = PGFL(JL,JK,YGFLC(JGFL)%MP)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDDO

  IF(LPC_FULL)THEN

    IF(LNHDYN) THEN
      PGMV(KST:KEN,1:NFLEVG,YT9%MSPD) = PGMV(KST:KEN,1:NFLEVG,YT0%MSPD)
      PGMV(KST:KEN,1:NFLEVG,YT9%MSVD) = PGMV(KST:KEN,1:NFLEVG,YT0%MSVD)
      IF (NVDVAR == 4) THEN
        PGMV(KST:KEN,1:NFLEVG,YT9%MSVDAUX)=PGMV(KST:KEN,1:NFLEVG,YAUX%MSVDAUX)
      ENDIF
      PGMV(KST:KEN,1:NFLEVG,YT9%MSPDL) =PGMV(KST:KEN,1:NFLEVG,YT0%MSPDL)
      PGMV(KST:KEN,1:NFLEVG,YT9%MSVDL) =PGMV(KST:KEN,1:NFLEVG,YT0%MSVDL)
      PGMV(KST:KEN,1:NFLEVG,YT9%MSPDM) =PGMV(KST:KEN,1:NFLEVG,YT0%MSPDM)
      PGMV(KST:KEN,1:NFLEVG,YT9%MSVDM) =PGMV(KST:KEN,1:NFLEVG,YT0%MSVDM)
    ENDIF

    DO JL=KST,KEN
      PGMVS(JL,YT9%MSP)  = PGMVS(JL,YT0%MSP)
      PGMVS(JL,YT9%MSPL) = PGMVS(JL,YT0%MSPL)
      PGMVS(JL,YT9%MSPM) = PGMVS(JL,YT0%MSPM)
    ENDDO

  ENDIF

ELSE

  ZREST  = 1.0_JPRB-(REPS1+REPS2)
  ZRESTM = 1.0_JPRB-(REPSM1+REPSM2)
  IF(.NOT.LDLSTEP) THEN
    DO JK=1,NFLEVG
      DO JL=KST,KEN
        PGMV(JL,JK,YT9%MU)=REPS1*PGMV(JL,JK,YT9%MU)+ZREST*PGMV(JL,JK,YT0%MU)
        PGMV(JL,JK,YT9%MV)=REPS1*PGMV(JL,JK,YT9%MV)+ZREST*PGMV(JL,JK,YT0%MV)
        PGMV(JL,JK,YT9%MDIV)= &
         & REPS1*PGMV(JL,JK,YT9%MDIV)+ZREST*PGMV(JL,JK,YT0%MDIV)
      ENDDO
      IF(NFTHER >= 1) THEN
        DO JL=KST,KEN
          PGMV(JL,JK,YT9%MT)  = &
           & REPS1*PGMV(JL,JK,YT9%MT) +ZREST*PGMV(JL,JK,YT0%MT)
          PGMV(JL,JK,YT9%MTL) = &
           & REPS1*PGMV(JL,JK,YT9%MTL)+ZREST*PGMV(JL,JK,YT0%MTL)
          PGMV(JL,JK,YT9%MTM) = &
           & REPS1*PGMV(JL,JK,YT9%MTM)+ZREST*PGMV(JL,JK,YT0%MTM)
        ENDDO
      ENDIF
      IF(LNHDYN) THEN
        DO JL=KST,KEN
          PGMV(JL,JK,YT9%MSPD) = &
           & REPSM1*PGMV(JL,JK,YT9%MSPD)+ZRESTM*PGMV(JL,JK,YT0%MSPD)
          PGMV(JL,JK,YT9%MSVD) = &
           & REPSM1*PGMV(JL,JK,YT9%MSVD)+ZRESTM*PGMV(JL,JK,YT0%MSVD)
          PGMV(JL,JK,YT9%MSPDL) = &
           & REPSM1*PGMV(JL,JK,YT9%MSPDL)+ZRESTM*PGMV(JL,JK,YT0%MSPDL)
          PGMV(JL,JK,YT9%MSVDL) = &
           & REPSM1*PGMV(JL,JK,YT9%MSVDL)+ZRESTM*PGMV(JL,JK,YT0%MSVDL)
          PGMV(JL,JK,YT9%MSPDM) = &
           & REPSM1*PGMV(JL,JK,YT9%MSPDM)+ZRESTM*PGMV(JL,JK,YT0%MSPDM)
          PGMV(JL,JK,YT9%MSVDM) = &
           & REPSM1*PGMV(JL,JK,YT9%MSVDM)+ZRESTM*PGMV(JL,JK,YT0%MSVDM)
        ENDDO
      ENDIF
    ENDDO
    IF (LNHDYN.AND.NVDVAR == 4) THEN
      PGMV(KST:KEN,1:NFLEVG,YT9%MSVDAUX)= &
       & REPSM1*PGMV(KST:KEN,1:NFLEVG,YT9%MSVDAUX) &
       & +ZRESTM*PGMV(KST:KEN,1:NFLEVG,YAUX%MSVDAUX)  
    ENDIF

    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LT9) THEN
        DO JK=1,NFLEVG
          DO JL=KST,KEN
            PGFL(JL,JK,YGFLC(JGFL)%MP9) = REPSM1*PGFL(JL,JK,YGFLC(JGFL)%MP9)+ &
             & ZRESTM*PGFL(JL,JK,YGFLC(JGFL)%MP)  
          ENDDO
        ENDDO
      ENDIF
    ENDDO

    DO JL=KST,KEN
      PGMVS(JL,YT9%MSP)  = REPS1*PGMVS(JL,YT9%MSP) +ZREST*PGMVS(JL,YT0%MSP)
      PGMVS(JL,YT9%MSPL) = REPS1*PGMVS(JL,YT9%MSPL)+ZREST*PGMVS(JL,YT0%MSPL)
      PGMVS(JL,YT9%MSPM) = REPS1*PGMVS(JL,YT9%MSPM)+ZREST*PGMVS(JL,YT0%MSPM)
    ENDDO

  ELSE
    PGMV(:,:,YT0%NDIM+1:) = 0.0_JPRB
    PGMVS(:,YT0%NDIMS+1:) = 0.0_JPRB
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LT9) THEN
        DO JK=1,NFLEVG
          DO JL=KST,KEN
            PGFL(JL,JK,YGFLC(JGFL)%MP9) = 0.0_JPRB
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPTF1',1,ZHOOK_HANDLE)
END SUBROUTINE GPTF1
