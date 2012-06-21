      SUBROUTINE DIWRGRFP(PREAL,PREALL,KNF,KBF)

!**** *diwrgrfp* - Routine to send and receive all distributed output 
!                  grid point fields for FULL-POS fields

!     Purpose.
!     --------
! Send and receive distributed output grid point fields from the required 
! processors, as specified on the NPROCA distribution.

! This routine is limited to the case NPROCB = 1, and NPROCA > 1

!**   Interface.
!     ----------
!        *CALL* *diwrgrfp*

!        Explicit arguments :
!        --------------------
!        PREAL    : global grid point fields to be received
!                 : (used only if KIND = 1)
!        PREALL   : if nproc is > 1 then PREALL are the distributed fields
!                 : (used only if KIND = 0)
!        KNF      : total number of fields to gather in this "chunk"
!        KBF      : number of the first field of the chunk in the global array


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
!        Valaparaiso Team at Meteo France

!     Modifications.
!     --------------
!        Original : 98-04    
!        Jean Latour : fusion from osndgpffp and orcvgpffp                   
!                      distribution on NSTROUT processors
!     ----------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT 
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMFPD   , ONLY : NFPD1
      USE YOMFPG   , ONLY : NFPRGPG  ,NFPRGPL  ,NFPRGPLX
      USE YOMFPIOS , ONLY : NFPXFLD
      USE YOMOP    , ONLY : NAGDIO
!
      USE YOMFPGIND, ONLY : NFPRGPNUM, NFPRGPIND
!
      IMPLICIT LOGICAL (L)
!
      REAL PREAL(NFPD1,KNF)
      REAL PREALL(NFPRGPL,KNF)
      REAL ZFLD(NFPRGPLX)

      INTEGER IPARAM, IERR, IOPROC, JFIELD
      INTEGER ICGLOB, ICFLD(KNF)
      INTEGER KBF, KNF
!  
      LOGICAL LEXIST, LGDONE, LWAIT, LWAITRECV(KNF,NPROCA)
!  
!   LWAITRECV(jf,kp) = true if one wait a message from proc kp for field jf
!   ------------------------------------------------------------------------
!  
      IF( NPROCB.GT.1 ) THEN
          CALL ABOR1(' DIWRGRFP: NPROCB IS GREATER THAN 1 ')
      ENDIF
      IF( NPROCA.LT.2 ) THEN
          CALL ABOR1(' DIWRGRFP: NPROCA IS NOT GREATER THAN 1 ')
      ENDIF
!
!     Send loop executed by all processors with NFPRGPL > 0
!
      IF ( NFPRGPL.GT.0 )THEN
         DO JFIELD=1,KNF
            IOPROC=NAGDIO(1,JFIELD)
            IF(IOPROC .NE. MYPROC) THEN
              IPARAM = (KBF - 1)  + JFIELD + 250
              ITAG = MTAGDISTGP+IPARAM*NPROC+MYPROC
              CALL MPE_SEND(PREALL(1,JFIELD),NFPRGPL,MREALT,IOPROC,
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' DIWRGRFP: GG ERROR IN MPE_SEND')
             ENDIF
           ELSE
!*  The field must be compressed by me : local contibution to PREAL
             DO JJ=1,NFPRGPL
                PREAL(NFPRGPIND(JJ,MYPROC),JFIELD)
     &               =PREALL(JJ,JFIELD)
             ENDDO
           ENDIF
         ENDDO
      ENDIF

!
!     Receive loop executed only in Processor IOPROC
!
          LGDONE=.FALSE.
          LWAITRECV=.FALSE.
          ICGLOB=0
          ICFLD=0
!  
!     Total number of messages to be received : ICGLOB
!     Number of messages to be received for field JFIELD : ICFLD(JFIELD)
!     Conditions for receiving a message from processor JA
!     for each field
!
      DO JFIELD=1,KNF
        IOPROC=NAGDIO(1,JFIELD)
        IF(IOPROC .EQ. MYPROC) THEN
          DO JA = 1,NPROCA
            LWAITRECV(JFIELD,JA)=.FALSE.
            IF(NFPRGPNUM(JA).NE.0 .AND. JA.NE.MYPROC) THEN
              LWAITRECV(JFIELD,JA) = .TRUE.
              ICFLD(JFIELD) = ICFLD(JFIELD) + 1
              ICGLOB=ICGLOB+1
            ENDIF
          ENDDO
        ENDIF
      ENDDO

      ILENB = NFPRGPLX

      DO WHILE( .NOT.LGDONE )

        DO JFIELD=1,KNF
          IOPROC=NAGDIO(1,JFIELD)
          IF(IOPROC .EQ. MYPROC) THEN
  
            IF(ICFLD(JFIELD) .GT. 0) THEN
            DO JA=1,NPROCA
              IF( LWAITRECV(JFIELD,JA) )THEN
                IRCV = JA

                IPARAM = (KBF - 1)  + JFIELD + 250
                ITAG = MTAGDISTGP+IPARAM*NPROC+IRCV
                LWAIT = .FALSE.

              CALL MPE_PROBE(IRCV,ITAG,0,LWAIT,LEXIST,IERR)

               IF( LEXIST ) THEN
                 ZFLD = 0.E0
                 CALL MPE_RECV(ZFLD,ILENB,MREALT,IRCV,
     &                 ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
                 IF( IERR.LT.0 )THEN
                   CALL ABOR1(' DIWRGRFP: GG ERROR IN MPE_RECV')
                 ENDIF

                 JJMAX=NFPRGPNUM(IRCV)
                 DO JJ=1,JJMAX
                   PREAL(NFPRGPIND(JJ,IRCV),JFIELD) = ZFLD(JJ)
	         ENDDO
c
                 ICGLOB=ICGLOB-1
                 ICFLD(JFIELD) = ICFLD(JFIELD) - 1
                 LWAITRECV(JFIELD,JA)=.FALSE.
               ENDIF
             ENDIF
          ENDDO       ! loop on NPROCA processors 
          ENDIF       ! ICFLD test
        ENDIF         ! NAGDIO test


        ENDDO         ! loop on KNF fields

        IF( ICGLOB.EQ.0 )  LGDONE=.TRUE.
        ENDDO        ! loop while
!
!  Security barrier for the tests 
!
!     CALL MPE_BARRIER(IERR)
!     IF( IERR.NE.0 )THEN
!        CALL ABOR1(' DIWRGRFP : ERROR IN MPE_BARRIER')
!     ENDIF
!
      
      RETURN
      END SUBROUTINE DIWRGRFP
