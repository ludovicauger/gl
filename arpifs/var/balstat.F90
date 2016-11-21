SUBROUTINE BALSTAT(YDGEOMETRY,PVOR,PDIV,PZZP,PFACT1,PFACT2)

!**** *BALSTAT*  - statistical tridiagonal linear balance equation

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height (p) and 
!           divergence conversion
!           using statistical balance equation

!**   Interface. CALL BALSTAT(...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        PVOR(NFLEVL,NSPEC2) total vorticity 
!        PDIV(NFLEVL,NSPEC2) total divergence
!        PFACT1(NSPEC2),PFACT2(NSPEC2)  balance equation coefficients 

!      Output:
!        PZZP(NFLEVL,NSPEC2)       horizontal linear balance results

!     Method.
!     -------
!       Solve statistical balance equation in spectral space
!       to convert vorticity into geopotential(P) and divergence.
!            (total = balanced + unbalanced )
!         The balance leads from correlation space :
!            (total Vor, unbal Div, unbal T/ps, unbal O3)
!         To model space :
!            (total Vor, total Div, total T/ps, total O3)
!         In 2 steps :

!       (1)     [P]tot = [A].[Vor]tot  (A=tridiag matrix for each m)
!                                      (Pt=total mass)

!       (2)  [T,ps]tot = [T,ps]unbal + [B].[P]tot + [C].[Div]unbal
!            [Div]tot  = [Div]unbal  + [D].[P]tot
!            [O3]tot   = [O3]unbal   + [E].[P]tot

!               (B,C,D,E=full vertical matrices for each n)

!         This routine does step 1.  Step 2 is performed by BALVERT.

!     Author.
!     -------
!      Original : 96-01-04 John Derber 

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIV(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZP(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFACT1(YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFACT2(YDGEOMETRY%YRDIM%NSPEC2) 
INTEGER(KIND=JPIM) :: INM, INM1, INM2, ISPA, JF, JM, JMLOC, JN, JRI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!      1. Solve balance equation.

IF (LHOOK) CALL DR_HOOK('BALSTAT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDLAP=>YDGEOMETRY%YRLAP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & MYMS=>YDLAP%MYMS, NASM0=>YDLAP%NASM0)

PZZP(:,:)=0.0_JPRB

!           1.1 statistical balance, step 1

M1_LOOP : DO JMLOC=1,NUMP
  JM=MYMS(JMLOC)
  IF(JM  ==  0)THEN
    PVOR(1:NFLEVL,NASM0(0))=0.0_JPRB
    PDIV(1:NFLEVL,NASM0(0))=0.0_JPRB
  ENDIF
  RI1_LOOP : DO JRI=0,MIN(1,JM)
    ISPA=NASM0(JM)-JM*2+JRI
!                                  first and last lines of matrix
    INM1=ISPA+JM*2
    INM2=ISPA+NSMAX*2
    IF (JM<NSMAX) THEN
      PZZP(1:NFLEVL,INM1)=PFACT1(INM1)*PVOR(1:NFLEVL,INM1+2)
!           PZZP(1:NFLEVL,INM2)=PFACT2(INM2)*PVOR(1:NFLEVL,INM2-2)
    ENDIF
!                                  central lines of tridiagonal matrix
    IF (JM+1<=NSMAX-1) THEN
      DO JN=JM+1,NSMAX-1
        INM=ISPA+JN*2
        DO JF=1,NFLEVL
          PZZP(JF,INM)=PFACT2(INM)*PVOR(JF,INM-2)+PFACT1(INM)*PVOR(JF,INM+2)
        ENDDO
      ENDDO
    ENDIF

  ENDDO RI1_LOOP
ENDDO M1_LOOP

!     ----------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BALSTAT',1,ZHOOK_HANDLE)
END SUBROUTINE BALSTAT
