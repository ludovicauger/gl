      SUBROUTINE SUMPRETR(KPROCA,KMYSETA,KPHASE,KMYSENDA,KMYRECVA)

!**** *SUMPRETR * - Routine to initialize recursive transposition tables

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUMPRETR *

!        Explicit arguments :  KPROCA   - number of PEs in A-direction (input)
!        --------------------  KMYSETA  - A-set number for this PE (input)
!                              KPHASE   - Level of recursion  (input)
!                              KMYSENDA - communication table for sends
!                              KMYRECVA - communication table for recvs
!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------
      IMPLICIT LOGICAL (L)

      INTEGER KMYSENDA(KPROCA-1), KMYRECVA(KPROCA-1)

!*       1.  Set up communication structure for recursive transposition
!            ----------------------------------------------------------
      ID = 0
      IDP = KPROCA
   15 IF (MOD(IDP,2) .NE. 0) GO TO 25
      IDP = IDP/2
      ID = ID+1
      GO TO 15
   25 IF (IDP.GT.2) ID=ID+1
      IF (KPHASE.GT.1.AND.ID.EQ.0.OR.KPHASE.GT.ID.AND.ID.GT.0.OR.
     &    KPHASE.LT.1) THEN
        CALL ABOR1( 'SUMPRETR:  INVALID CHOICE OF KPHASE ')
      ENDIF

      IFRST = 1
      ILST = KPROCA
      ILEN = KPROCA
      IDMS = 0
      DO JMSG=1,KPHASE-1
        ILEN = ILEN/2
        IF (KMYSETA.GE.IFRST+ILEN) THEN
          IFRST = IFRST+ILEN
          KMYSENDA(JMSG) = KMYSETA-ILEN
        ELSE
          ILST = ILST-ILEN
          KMYSENDA(JMSG) = KMYSETA+ILEN
        ENDIF
        KMYRECVA(JMSG) = KMYSENDA(JMSG)
        CALL MSGS (KMYRECVA(JMSG), IDMS, JMSG-1)
        IDMS = IDMS+2**(JMSG-1)
      ENDDO

      ISEND = KMYSETA
      IREC = KMYSETA
      IMSG = KPHASE-1
      IDIM = 2**(KPHASE-1)
      DO J=IFRST,ILST-1
        ISEND = ISEND-1
        IREC = IREC+1
        IF (ISEND.LT.IFRST) ISEND = ILST
        IF (IREC .GT. ILST) IREC = IFRST
        IMSG = IMSG+1
        KMYSENDA(IMSG) = ISEND
        KMYRECVA(IMSG) = IREC
        CALL MSGS (IREC,IDMS,KPHASE-1)
        IDMS = IDMS+IDIM
      ENDDO

      RETURN
      END SUBROUTINE SUMPRETR


