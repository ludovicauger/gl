      SUBROUTINE EBALSTAT(KFLEV,KSMAX,KESM0,KSPEC2,
     &                    PVOR,PDIV,PHUM,
     &                    PZZP,PFACT)

!**** *BALSTAT*  - statistical linear balance equation

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height (p) and 
!           divergence conversion
!           using statistical balance equation

!**   Interface. CALL EBALSTAT(...)
!     ----------

!     Explicit arguments :
!     --------------------
!      Input:
!        KFLEV number of fields to process
!        KSMAX truncation n of spectral arrays
!        KESM0(0:KSMAX) index of spectral array coeff (n,m) for each m
!        KSPEC2 dimension of spectral arrays=nspec2
!        PVOR(KFLEV,KSPEC2) total vorticity 
!        PDIV(KFLEV,KSPEC2) total divergence
!        PHUM(KFLEV,KSPEC2) total humidity
!        PFACT(KSPEC2) balance equation coefficients 

!      Output:
!        PZZP(KFLEV,KSPEC2)       horizontal linear balance results

!     Method.
!     -------
!       Solve statistical balance equation in spectral space
!       to convert vorticity into geopotential(P), divergence and spec. hum.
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
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLSUR   ,NUMP
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPL4M

      IMPLICIT LOGICAL(L)

      INTEGER,INTENT(IN) :: KFLEV,KSMAX,KESM0(0:KSMAX),KSPEC2
      REAL,INTENT(INOUT) :: PVOR(NFLSUR,KSPEC2)
      REAL,INTENT(INOUT) :: PDIV(NFLSUR,KSPEC2)
      REAL,INTENT(INOUT) :: PHUM(NFLSUR,KSPEC2)
      REAL,INTENT(IN) :: PFACT(KSPEC2) 
      REAL,INTENT(OUT) ::  PZZP(NFLSUR,KSPEC2)

!     ------------------------------------------------------------------

!      1. Solve balance equation.

      PZZP(:,:)=0.

!           1.1 statistical balance, step 1

!ms  it should be enough through NSPEC2, but to keep in touch with
!    L. Berre's calculations, I'll rather do it through jm loop
!
!ms      DO INM=1,KSPEC2
!ms        PZZP(:,INM)=PFACT(INM)*PVOR(:,INM)
!ms      ENDDO

         DO JMLOC=1,NUMP
           JM=MYMS(JMLOC)
           DO JN=0,NCPL4M(JM)-1
             INM=KESM0(JM)+JN
             PZZP(:,INM)=PFACT(INM)*PVOR(:,INM)
           ENDDO
         ENDDO

!     ----------------------------
      RETURN
      END SUBROUTINE EBALSTAT
