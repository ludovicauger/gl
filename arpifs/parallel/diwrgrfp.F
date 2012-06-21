      SUBROUTINE DIWRGRFP(PREAL,PREALL,KNFT,KFPD1,KAFPIO,
     & KFPRGPL,KFPRGPLX,KFPRGPIND,KFPRGPNUM,KNFL )

!**** *diwrgrfp* - Routine to send and receive all distributed output 
!                  grid point fields for FULL-POS fields

!     Purpose.
!     --------
! Send and receive distributed output grid point fields from the required 
! processors, as specified on the NPRGPNS distribution.

! This routine is limited to the case NPRGPEW = 1, and NPRGPNS > 1

!**   Interface.
!     ----------
!        *CALL* *diwrgrfp*

!        Explicit arguments :
!        --------------------
!        PREAL    : global grid point fields to be received
!        PREALL   : local grid point fields to send
!        KNFT      : total number of fields
!        KFPD1    : total number of gridpoints in PREAL
!        KAFPIO   : control array to distribute global fields
!        KFPRGPL  : number of gridpoints on the processor at output distribution
!        KFPRGPLX : max. " (max taken among all processors)
!        KFPRGPIND(i,j)=k mean: i-th gridpoint on j-th processor is k-th global gp 
!        KFPRGPNUM: number of gridpoints on each processor
!        KNFL     : number of local fields on output distribution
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
!                      distribution on several processors
!        R. El Khatib 98-08-20 Cleanups
!        G. Radnoti   98-10-17 rewriting: generalization (gp pointer come from dummy) 
!                                         fewer packets
!                                         no need of counting messages 
!     ----------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT 
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS   ,NPRGPEW

!
      IMPLICIT LOGICAL (L)
!
      REAL PREAL(KFPD1,KNFL)
      REAL PREALL(KFPRGPL,KNFT)
      INTEGER KFPRGPIND(KFPRGPLX,NPRGPNS),KFPRGPNUM(NPRGPNS)

      REAL, ALLOCATABLE :: ZFLD(:,:)
      INTEGER IPARAM, IERR,  JFLD
      INTEGER KAFPIO(KNFT)
      INTEGER KNFT
      INTEGER INUMFIE(NPRGPNS),INDFIE(NPRGPNS,KNFT)

!     INUMFIE : number of fields in each proc.
!     INDFIE  : fields index for each field of each proc.
!  
      LOGICAL LLEXIST, LLGDONE, LLWAIT, LLWAITRECV(NPRGPNS)
!  
!   LLWAITRECV(kp) = true if i wait a message from proc kp 
!   -----------------------------------------------------
!  
      IF( NPRGPEW.GT.1 ) THEN
          CALL ABOR1(' DIWRGRFP: NPRGPEW IS GREATER THAN 1 ')
      ENDIF
      IF( NPRGPNS.LT.2 ) THEN
          CALL ABOR1(' DIWRGRFP: NPRGPNS IS NOT GREATER THAN 1 ')
      ENDIF
!
! computing field pointers
! INUMFIE(MYPROC) === KNFL
      INUMFIE(:)=0
      DO JROC=1,NPRGPNS
        INUMFIE(JROC)=COUNT(KAFPIO.EQ.JROC)
      ENDDO
      IF (INUMFIE(MYPROC).EQ.KNFL) THEN
        INFLX=MAXVAL(INUMFIE(1:NPRGPNS))
        ALLOCATE (ZFLD(KFPRGPLX,INFLX))
      ELSE
        CALL ABOR1('inconsistent value if KNFL in DIWRGRFP')
      ENDIF

      DO JROC=1,NPRGPNS
        ICOUNT=0
        DO JFLD=1,KNFT
          IF (KAFPIO(JFLD).EQ.JROC) THEN
            ICOUNT=ICOUNT+1
            INDFIE(JROC,ICOUNT)=JFLD
          ENDIF
        ENDDO
      ENDDO
!
!     Send loop executed by all processors with KFPRGPL > 0
!

      IF ( KFPRGPL.GT.0 ) THEN
        DO JROC=1,NPRGPNS
          DO JFLD=1,INUMFIE(JROC)
           ZFLD(1:KFPRGPL,JFLD)=PREALL(1:KFPRGPL,INDFIE(JROC,JFLD))
          ENDDO
          IF (JROC.NE.MYPROC) THEN          
            IF (INUMFIE(JROC).GT.0) THEN
              IPARAM =  250
              ITAG = MTAGDISTGP+IPARAM*NPROC+MYPROC
!             send a message with bunch of fields to JROC            
              CALL MPE_SEND(ZFLD,KFPRGPLX*INUMFIE(JROC),MREALT,JROC,
     &         ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' DIWRGRFP: GG ERROR IN MPE_SEND')
              ENDIF
            ENDIF
          ELSE
!           The local field belongs to me : local contibution to PREAL
            DO JFLD=1,INUMFIE(JROC)
              DO JJ=1,KFPRGPL
                PREAL(KFPRGPIND(JJ,MYPROC),JFLD)=ZFLD(JJ,JFLD)
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!
!     Receive loop executed  only if i have
!     something to receive
!
      IF (KNFL.GT.0) THEN
         LLGDONE=.FALSE.
         LLWAITRECV=.TRUE.
!  
!
! from myself i dont want message
         LLWAITRECV(MYPROC)=.FALSE.
         DO WHILE (.NOT.LLGDONE)
           LLGDONE=.TRUE.
           DO JA = 1,NPRGPNS
              IF (KFPRGPNUM(JA).GT.0.AND.LLWAITRECV(JA)) THEN
! I want to get KFPRGPNUM(JA) gridpoints from processor JA 
                  IRCV = JA
                  IPARAM =  250
                  ITAG = MTAGDISTGP+IPARAM*NPROC+IRCV
                  LLWAIT = .FALSE.
                  CALL MPE_PROBE(IRCV,ITAG,0,LLWAIT,LLEXIST,IERR)                    
                  IF ( LLEXIST ) THEN
                    ZFLD = 0.E0
                    ILENB=KFPRGPLX*KNFL
                    CALL MPE_RECV(ZFLD,ILENB,MREALT,IRCV,ITAG,0,0,0,
     &               ILENR,ISENDER,ITAGR,IERR)
                    IF ( IERR.LT.0 ) THEN
                      CALL ABOR1(' DIWRGRFP: GG ERROR IN MPE_RECV')
                    ENDIF
                    LLWAITRECV(JA)=.FALSE.
! copy zfld to its right place
                    DO JFLD=1,KNFL
                     DO JPOINT=1,KFPRGPNUM(JA)
                      PREAL(KFPRGPIND(JPOINT,JA),JFLD)=ZFLD(JPOINT,JFLD)
                     ENDDO
                    ENDDO
                  ELSE
! I still have to wait at least for one message
                    LLGDONE=.FALSE.
                  ENDIF
              ENDIF
           ENDDO
         ENDDO    ! loop while
      ENDIF
      DEALLOCATE(ZFLD)
      RETURN
      END SUBROUTINE DIWRGRFP
