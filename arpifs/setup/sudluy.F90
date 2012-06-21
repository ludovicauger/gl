SUBROUTINE SUDLUY(KLX,KVX,KVXS,KDIA,KS0,KLUX,PD,KNOSYM,PLU)

#ifdef DOC

!**** *SUDLUY*   - Decomposition of a set of sparse banded matrixes.

!     Purpose.    Decomposition LU of a set of sparse banded matrixes.
!     --------

!     Matrix to factorise has KDIA non-zero upper diagonals from the main
!     diagonal and KDIA non-zero lower diagonals from the main diagonal.
!     External diagonals contain zero. For example, for a tridiagonal
!     matrix KDIA=1, for a diagonal matrix KDIA=0.
!     There are KVX matrixes to be factorised. Vectorisation is performed
!     on index JV = 1 to KVX.
!     This routine does not use any CRAY routine.

!    Example, for KLX=5, KDIA=2, matrix number l:

!    I PD(l,1, 0)  PD(l,1, 1)  PD(l,1, 2)      0           0      I
!    I PD(l,1,-1)  PD(l,2, 0)  PD(l,2, 1)  PD(l,2, 2)      0      I
!    I PD(l,1,-2)  PD(l,2,-1)  PD(l,3, 0)  PD(l,3, 1)  PD(l,3, 2) I
!    I     0       PD(l,2,-2)  PD(l,3,-1)  PD(l,4, 0)  PD(l,4, 1) I
!    I     0           0       PD(l,3,-2)  PD(l,5,-1)  PD(l,5, 0) I

!                      EQUAL

!    I PLU(l,1, 0)      0           0           0           0      I
!    I PLU(l,1,-1) PLU(l,2, 0)      0           0           0      I
!    I PLU(l,1,-2) PLU(l,2,-1) PLU(l,3, 0)      0           0      I
!    I      0      PLU(l,2,-2) PLU(l,3,-1) PLU(l,4, 0)      0      I
!    I      0           0      PLU(l,3,-2) PLU(l,4,-1) PLU(l,5, 0) I

!                      TIMES

!    I      1      PLU(l,1,1)  PLU(l,1,2)       0           0     I
!    I      0           1      PLU(l,2,1)  PLU(l,2,2)       0     I
!    I      0           0           1      PLU(l,3,1)  PLU(l,3,2) I
!    I      0           0           0           1      PLU(l,4,1) I
!    I      0           0           0           0           1     I

!**   Interface.
!     ----------
!        *CALL* *SUDLUY( ... )

!        Explicit arguments :
!        --------------------
!        INPUT:
!         KLX:            - Dimension of the system.
!         KVX:            - Number of matrixes to be factorised.
!         KVXS:           - Surdimension associated to KVX.
!         KDIA:           - Number of lower and upper non-zero diagonals.
!         KS0,KLUX:       - For dimensioning array PLU.
!                           KLUX > or = KLX; KS0 > or = 0.
!         PD:             - contains non-zero diagonals of the
!                           initial matrix (see figure above).
!                           All minor determinants of this
!                           matrix must be non zero.
!         KNOSYM:         - KNOSYM=1: PD is a set of non-symmetric matrixes.
!                           KNOSYM=0: PD is a set of symmetric matrixes.
!                           Other integer values are forbidden.
!        OUTPUT:
!         PLU:            - contains non-zero diagonals of the lower
!                           triangular matrix (see figure above)
!                           and non-zero diagonals of the upper
!                           triangular matrix (see figure above).

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: FEBRUARY 1995.

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVXS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KS0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNOSYM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(KVXS,KLX,-KDIA:(KNOSYM*KDIA)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLU(KVXS,(1-KS0):(KLUX-KS0),-KDIA:(KNOSYM*KDIA)) 
!     INPUT:
!     OUTPUT:
INTEGER(KIND=JPIM) :: IDIA, JDIA, JIT, JL, JV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF PLU.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUDLUY',0,ZHOOK_HANDLE)
DO JDIA=-KDIA,KNOSYM*KDIA
  DO JL=1,KLX
    DO JV=1,KVX
      PLU(JV,JL,JDIA)=PD(JV,JL,JDIA)
    ENDDO
  ENDDO
ENDDO

IF (KNOSYM == 1) THEN

  DO JL=1,KLX

    IDIA=MIN(KDIA,KLX-JL)

    DO JDIA=-IDIA,0
      DO JIT=1,MIN(JL-1,KDIA+JDIA)
        DO JV=1,KVX
          PLU(JV,JL,JDIA)=PLU(JV,JL,JDIA)&
           & -PLU(JV,JL-JIT,JDIA-JIT)*PLU(JV,JL-JIT,JIT)  
        ENDDO
      ENDDO
    ENDDO

    DO JDIA=1,IDIA

      DO JIT=1,MIN(JL-1,KDIA-JDIA)
        DO JV=1,KVX
          PLU(JV,JL,JDIA)=PLU(JV,JL,JDIA)&
           & -PLU(JV,JL-JIT,-JIT)*PLU(JV,JL-JIT,JDIA+JIT)  
        ENDDO
      ENDDO
      DO JV=1,KVX
        PLU(JV,JL,JDIA)=PLU(JV,JL,JDIA)/PLU(JV,JL,0)
      ENDDO

    ENDDO

  ENDDO

ELSEIF (KNOSYM == 0) THEN

  DO JL=1,KLX

    IDIA=MIN(KDIA,KLX-JL)

    DO JDIA=-IDIA,0
      DO JIT=1,MIN(JL-1,KDIA+JDIA)
        DO JV=1,KVX
          PLU(JV,JL,JDIA)=PLU(JV,JL,JDIA)&
           & -PLU(JV,JL-JIT,JDIA-JIT)*PLU(JV,JL-JIT,-JIT)/PLU(JV,JL-&
           & JIT,0)  
        ENDDO
      ENDDO
    ENDDO

  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDLUY',1,ZHOOK_HANDLE)
END SUBROUTINE SUDLUY

