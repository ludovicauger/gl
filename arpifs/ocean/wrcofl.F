      SUBROUTINE WRCOFL(PSTRDU,PZREAL)

!**** *WRCOFL* - transfers data from a NBDYSZ-array to a NGPTOTG-array.

!     Purpose.
!     --------
!      Transfers data from a NBDYSZ-array (with extra-longitudes and 
!      extrapolar latitudes) to a NGPTOTG-array (without extra-longitudes and
!      without extrapolar latitudes).
!      Only works for shared-memory (useless for distributed memory). 

!**   Interface.
!     ----------
!        *CALL* *WRCOFL(PSTRDU,PZREAL)

!        Explicit arguments :
!        --------------------
!         PSTRDU  - input NBDYSZ-array 
!         PZREAL  - output NGPTOTG-array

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
!        Modified 98-08-10 by K. YESSAD: 
!         - removal of LRPOLE option.
!           The consequence is that no polar value is computed nor stored
!           in PZREAL, where the non polar values are stored from now on in 
!           elements 1 to NGPTOTG.
!         - use the DM-global variables NDGLG, NLOENG.
!         - correction of false or obsolete comments.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NBDYSZ   ,NGPTOTG

      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PSTRDU(NBDYSZ)

!     OUTPUT:
      REAL PZREAL(NGPTOTG)

!     ------------------------------------------------------------------

!*       1.0   FILL PZREAL
!              -----------

      INDEX=0
      DO JGL=1,NDGLG
        DO JLON=1,NLOENG(JGL)
          PZREAL(INDEX+JLON) = PSTRDU(NSTAGP(JGL)+JLON)
        ENDDO
        INDEX=INDEX+NLOENG(JGL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCOFL
