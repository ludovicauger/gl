      SUBROUTINE GATHFLNM(CNOMA,KNOMA,PVALCO,KLONGD,KDIM,KTAG,KFIELD,
     &           CDTYPE,KFPLEV,PMEANLOC,PMINLOC,PMAXLOC)


!**** *GATHFLNM*  Communicate arrays of compressed fields to the first processor
!                 and FULLPOS norms

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GATHFLNM(CNOMA,KNOMA,PVALCO,KLONGD,KDIM,KTAG,
!                         CDTYPE,KFPLEV,PMEANLOC,PMINLOC,PMAXLOC)

!        Explicit arguments :
!        --------------------
!   		CNOMA : character*16
!		KNOMA : effective length of CNOMA
!		PVALCO : compressed field
!		KLONGD : effective length (in REAL 64 bits) of PVALCO
!		KDIM : Declared dimension of PVALCO in calling routine
!		KTAG : loop index in calling routine
!		KFIELD : loop index in calling routine
!
!               CDTYPE  : type of field
!               KFPLEV  : "level" of field
!               PMEANLOC: mean of field
!               PMINLOC : min of field
!               PMAXLOC : max of field

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation
!	the dimension of local array MESS MUST be equal to local value of MAXMESS
!       (if declaration of CNOMA changes, then MAXMESS must be changed accordingly)

!     Externals.
!     ----------
!     SCATMSG, divide a received message into arrays of different types
!     GATHMSG, concatenate several arrays of different types in one message

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original: 98-02-19
!        Optimized : 98-06  : Only one message sent or received,      
!                             Introduce scatmsg and gathmsg
!                             Add norms parameters to message (8 integers)
!     ---------------------------------------------------------------------

      USE PARFPOS  , ONLY : JPOSDOM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGPART
      USE YOMMPI   , ONLY : MREALT   ,MINTET
      USE YOMOP    , ONLY : MAXFIELD

      IMPLICIT LOGICAL (L)

      CHARACTER*(16) CNOMA
      REAL PVALCO(KDIM)
      INTEGER KNOMA,KLONGD
      INTEGER MCHAR
      INTEGER MESS(2*KDIM+27)

      CHARACTER*1 CDTYPE
      INTEGER KFPLEV 
      REAL PMEANLOC, PMINLOC, PMAXLOC

!     ------------------------------------------------------------------

      MAXMESS = 2*KDIM+16+3+8
      MESS=0

      IF ( NPROC.GT.1 ) THEN

        ITAGR=MTAGPART+KFIELD*MAXFIELD*NPROC+KFIELD*JPOSDOM+KTAG

        IF (MYPROC.EQ.1) THEN

          CALL MPE_RECV(MESS,MAXMESS,MINTET,-1,ITAGR,0,0,0,JMSGLEN,
     &                  JSENDR,JTAGR,IERR)
          IF (JMSGLEN.NE.MESS(3)) CALL ABOR1('GATHFLNM: RECEIVED'//
     &                           ' MESSAGE LENGTH OF WRONG SIZE')
!
          PVALCO = 0.0
          KNOMA=0
          CNOMA = ' '
          CDTYPE= ' '
          KFPLEV=0
          PMEANLOC=0.0
          PMINLOC=0.0
          PMAXLOC=0.0
          CALL SCATMSG(CNOMA,KNOMA,PVALCO,KLONGD,MESS,MAXMESS,
     &                 CDTYPE,KFPLEV,PMEANLOC,PMINLOC,PMAXLOC)

        ELSE
          
          MSGLON = 2*KLONGD + KNOMA + 3 + 8
          CALL GATHMSG(CNOMA,KNOMA,PVALCO,KLONGD,MESS,MSGLON,
     &                 CDTYPE,KFPLEV,PMEANLOC,PMINLOC,PMAXLOC)
!
          CALL MPE_SEND(MESS,MSGLON,MINTET,1,ITAGR,0,0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHFLNM : ERROR IN MPE_SEND')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE GATHFLNM
