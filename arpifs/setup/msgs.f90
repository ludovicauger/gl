      SUBROUTINE MSGS (KMYPRO, KDMS, KDP)


      USE YOMMP    , ONLY : MYMSGS
      USE YOMCT0   , ONLY : NPRGPNS

#ifdef DOC

!**** *MSGS* - Routine to define recursive communication pattern

!     Purpose.
!     --------
!           Calculate MYMSGS for COMMON yommp

!**   Interface.
!     ----------
!        *CALL* *MSGS (KMYPRO, KDMS, KDP)

!        Explicit arguments : KMYPRO -
!        -------------------- KDMS   -
!                             KDP    -

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!             MPP Group  *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01 
!        WARNING  : probably needs modifications to allow
!                   NPRGPNS to differ from NPRTRW

!     ---------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

      INTEGER IAUX(NPRGPNS), ILENG(NPRGPNS)

      IFIRST =1
      ILAST  =NPRGPNS
      ILEN   =NPRGPNS
      IDMSG  =0

      DO JMSG=1,KDP
        ILEN = ILEN/2
        IF (KMYPRO.GE.IFIRST+ILEN) THEN
          IFIRST = IFIRST+ILEN
          ILENG(JMSG) = -ILEN
        ELSE
          ILAST = ILAST-ILEN
          ILENG(JMSG) = ILEN
        ENDIF
        ILMSG = 2**(JMSG-1)
        DO JI = 1,ILMSG
          IAUX(JI+IDMSG) = JMSG
          MYMSGS(JI+IDMSG+KDMS) = KMYPRO+ILENG(JMSG)
        ENDDO

        DO JIM=JMSG-1,1,-1
          IND = 0
          II  = ILMSG
          ILMSG1 = 2**(JIM-1)
          IK1 = JIM
   15     IF (II.GT.0) THEN
            IF (IAUX(II+IDMSG).EQ.JIM+1) THEN
              IND = IND+1
            ELSE
              IND = 0
            ENDIF

            IF (IND.EQ.2) THEN
              ILMSG2 = ILMSG1
              IK2 = IK1
   20         IF (ILMSG2.GT.0) THEN
                DO JK=0,ILMSG2-1
                  IAUX(II+IDMSG-JK) = IK2
                  MYMSGS(II+IDMSG-JK+KDMS)=
     &             MYMSGS(II+IDMSG-JK+KDMS)+ILENG(IK2)
                ENDDO
                II = II-ILMSG2
                ILMSG2 = ILMSG2/2
                IK2 = IK2-1
                GO TO 20
              ENDIF
            ELSE
              II = II-1
            ENDIF

            GO TO 15
          ENDIF
        ENDDO
        IDMSG = IDMSG+ILMSG
      ENDDO
      MYMSGS(IDMSG+1+KDMS) = KMYPRO

      DO JK=KDMS+2,KDMS+IDMSG+1
        DO J=JK,KDMS+2,-1
          IF (MYMSGS(J).LE.MYMSGS(J-1)) THEN
            IAUXIL = MYMSGS(J)
            MYMSGS(J) = MYMSGS(J-1)
            MYMSGS(J-1) = IAUXIL
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE MSGS
