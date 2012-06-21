      SUBROUTINE WRCOFL(PSTRDU,PZREAL)

!**** *WRCOFL* - auxiliaire de wrco

!     Purpose.
!     --------
!     Resolution du pb point aux poles

!**   Interface.
!     ----------
!        *CALL* *WRCOFL(PSTRDU,PZREAL)

!        Explicit arguments :     PSTRDU - tableau depart
!        --------------------     PZREAL - tableau d'arrivee


!     Method.
!     -------
!        See documentation



!     Author.
!     -------
!        Christine Dreveton (par analogie avec WRTRA)

!     Modifications.
!     --------------
!        Original : 92-05-25
!        P. Marquet : 96-09-18 : Changes after unsigned modifs (15R2) of
!                  G. Mosdzynski : yomgco,suallo,sugem2,sugco,wrco,cumco
!        Modified 97-03-20 by M. Deque (fix of the above modifs)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON
      USE YOMCT0   , ONLY : LRPOLE
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL (L)

      REAL PSTRDU(NBDYSZ), PZREAL(NDLON*(NDGL+2))

!     ------------------------------------------------------------------


!*       1.0   COMPUTE MEAN OF ROW CLOSEST TO POLES
!              -------------------------------------


      LLPOLE=LRPOLE.AND.NDGSA.LE.0
      IF (LLPOLE) THEN
        IDEB=0
        IFIN=NDGL+1
        Z1=0.
        Z2=0.
      ELSE
        IDEB=1
        IFIN=NDGL
        Z1=0.
        Z2=0.
        DO JLON=1,NLOEN(1)
          Z1=Z1+PSTRDU(NSTAGP(1)+   JLON)/NLOEN(1)
          Z2=Z2+PSTRDU(NSTAGP(NDGL)+JLON)/NLOEN(NDGL)
        ENDDO
      ENDIF

      IF(LLPOLE) THEN
        INDEX=0
      ELSE
        INDEX=NLOEN(1)
      ENDIF
      DO JGL=IDEB,IFIN
        DO JLON=1,NLOEN(JGL)
          PZREAL(INDEX+JLON) = PSTRDU(NSTAGP(JGL)+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JGL)
      ENDDO
      IF(.NOT.LLPOLE) THEN
        DO JLON=1,NLOEN(1)
          PZREAL(JLON)      =Z1
          PZREAL(INDEX+JLON)=Z2
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCOFL
