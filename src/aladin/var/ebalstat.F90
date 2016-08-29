SUBROUTINE EBALSTAT(YDGEOMETRY,KSMAX,KMYMS,KNCPL4M,KESM0,KSPEC2,PVOR,PZZP,PFACT)

!**** *BALSTAT*  - statistical linear balance equation

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height (p) conversion
!           using statistical balance equation

!**   Interface. CALL EBALSTAT(...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        KSMAX truncation n of spectral arrays
!        KESM0(0:KSMAX) index of spectral array coeff (n,m) for each m
!        KSPEC2 dimension of spectral arrays=nspec2
!        PVOR(NFLSUR,KSPEC2) total vorticity
!        PFACT(KSPEC2) balance equation coefficients

!      Output:
!        PZZP(NFLSUR,KSPEC2)       horizontal linear balance results

!     Method.
!     -------
!       Solve statistical balance equation in spectral space
!       to convert vorticity into geopotential(P)
!            (total = balanced + unbalanced )
!         The balance leads from correlation space :
!            (total Vor, unbal Div, unbal T/ps, unbal q)
!         To model space :
!            (total Vor, total Div, total T/ps, total q)
!         In 2 steps :

!       (1)     [P]tot = [A].[Vor]tot  (A=diag matrix for each m)
!                                      (Pt=total mass)

!       (2)  [T,ps]tot = [T,ps]unbal + [B].[P]tot + [C].[Div]unbal
!            [Div]tot  = [Div]unbal  + [D].[P]tot
!            [q]tot  = [q]unbal + [E].[P]tot + [F].[Div]unbal + [G].[T,ps]unbal

!               (B,C,D,E,F,G=full vertical matrices for each n)

!         This routine does step 1.  Step 2 is performed by EBALVERT.

!     Author.    Maria SIROKA (based on balstat + L. Berre's documentation)
!     -------

!     Modifications.
!     --------------
!        Original : 98-06-24 M. Siroka
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCPL4M(0:YDGEOMETRY%YRDIM%NMSMAX)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMYMS(YDGEOMETRY%YRDIM%NUMP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KESM0(0:KSMAX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(YDGEOMETRY%YRDIMV%NFLSUR,KSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZZP(YDGEOMETRY%YRDIMV%NFLSUR,KSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFACT(KSPEC2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INM, JM, JMLOC, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBALSTAT',0,ZHOOK_HANDLE)

ASSOCIATE(NUMP=>YDGEOMETRY%YRDIM%NUMP, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NFLSUR=>YDGEOMETRY%YRDIMV%NFLSUR )
!     ------------------------------------------------------------------

!      1. Solve balance equation.

PZZP(:,:)=0.0_JPRB

!           1.1 statistical balance, step 1

!ms  it should be enough through NSPEC2, but to keep in touch with
!    L. Berre's calculations, I'll rather do it through jm loop

!ms      DO INM=1,KSPEC2
!ms        PZZP(:,INM)=PFACT(INM)*PVOR(:,INM)
!ms      ENDDO

DO JMLOC=1,NUMP
  JM=KMYMS(JMLOC)
  DO JN=0,KNCPL4M(JM)-1
    INM=KESM0(JM)+JN
    PZZP(:,INM)=PFACT(INM)*PVOR(:,INM)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EBALSTAT',1,ZHOOK_HANDLE)
END SUBROUTINE EBALSTAT
