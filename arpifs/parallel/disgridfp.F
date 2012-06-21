      SUBROUTINE DISGRIDFP(PREAL,PREALL,KNF,KFPD1,
     & KFPRGPL,KFPRGPLX,KFPRGPIND,KFPRGPNUM,KNFL,KSTRIN)

!**** *diwrgrfprev* - Routine to send and receive all distributed output 
!                  grid point fields for FULL-POS fields (reverse of diwrgrfp)

!     Purpose.
!     --------
! Send and receive distributed output grid point fields from the required 
! processors, as specified on the NPROCA distribution.

! This routine is limited to the case NPROCB = 1, and NPROCA > 1
! and contiguous field distribution
!**   Interface.
!     ----------
!        *CALL* *diwrgrfprev*

!        Explicit arguments :
!        --------------------
!        PREAL    : global grid point fields to be sent 
!        PREALL   : local grid point fields to receive 
!        KNF      : total number of fields
!        KFPD1    : total number of gridpoints in PREAL
!        KFPRGPL  : number of local gridpoints (for output distribution)
!        KFPRGPLX : max. "
!        KFPRGPIND(j,i): global point index of j-th point on i-th processor
!        KFPRGPNUM: number of points on each processor (for output distrib.)   
!          (  KFPRGPL=KFPRGPNUM(MYPROC) )
!        KNFL     : number of local fields (for input distribution)
!        KSTRIN   : number of active processors on input distribution
!                   (with contiguous field distribution!!!!)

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
!       G. Radnoti  

!     Modifications.
!     --------------
!        Original : 98-10    
!  Remark: contiguous field distribution is assumed on input!!
! 1st proc: field1   ... fieldk 
! 2nd proc: fieldk+1 ... field2k 
!    ....
!
!     ----------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT 
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB

!
      IMPLICIT LOGICAL (L)
!
      REAL PREAL(KFPD1,KNFL)
      REAL PREALL(KFPRGPL,KNF)
      INTEGER KFPRGPIND(KFPRGPLX,NPROCA),KFPRGPNUM(NPROCA)

      REAL ZFLD(KFPRGPLX,KNF)
      INTEGER IPARAM, IERR,JFLD
      INTEGER KNF,KNFL,KSTRIN
      INTEGER ISTA(KSTRIN)
!  
      LOGICAL LLEXIST, LLGDONE, LLWAIT, LLWAITRECV(NPROCA)
!  
!   LLWAITRECV(kp) = true if i wait a message from proc kp 
!   -----------------------------------------------------------
! 
! ISTA: index of first field on each processor  
      IFLDSL=KNF/KSTRIN
      IMOD=KNF-(IFLDSL*KSTRIN)
      ISUM=0
      DO JPROC=1,KSTRIN
              ISTA(JPROC)=ISUM+1
              ISUM=ISUM+IFLDSL+MIN(1,IMOD/JPROC)
      ENDDO

      IF( NPROCB.GT.1 ) THEN
          CALL ABOR1(' DIWRGRFP: NPROCB IS GREATER THAN 1 ')
      ENDIF
      IF( NPROCA.LT.2 ) THEN
          CALL ABOR1(' DIWRGRFP: NPROCA IS NOT GREATER THAN 1 ')
      ENDIF
!
!     Send loop executed by all processors with KNFL > 0
!
      IF (KNFL.GT.0) THEN    
          DO JPROC=1,NPROCA
           IF (JPROC.NE.MYPROC) THEN
            ZFLD(:,:)=0.
            DO JFLD=1,KNFL
            DO JPOINT=1,KFPRGPNUM(JPROC)
             ZFLD(JPOINT,JFLD)=
     &       PREAL(KFPRGPIND(JPOINT,JPROC),JFLD)
            ENDDO
            ENDDO
! I send a packet to processor JPROC, if he has something to receive
            IF (KFPRGPNUM(JPROC).GT.0) THEN
             IPARAM =  250
             ITAG = MTAGDISTGP+IPARAM*NPROC+MYPROC
             CALL MPE_SEND(ZFLD,KFPRGPLX*KNFL,
     &        MREALT,JPROC,ITAG,
     &        0,0,0,IERR)
               IF( IERR.LT.0 )THEN
                CALL ABOR1(' DIWRGRFP: GG ERROR IN MPE_SEND')
               ENDIF
            ENDIF
           ELSE
! packet belongs to me
            DO JPOINT=1,KFPRGPL
             DO JFLD=1,KNFL
             PREALL(JPOINT,ISTA(MYPROC)+JFLD-1)=
     &       PREAL(KFPRGPIND(JPOINT,MYPROC),JFLD)
             ENDDO
            ENDDO 
           ENDIF
          ENDDO  
      ENDIF
!
!     Receive loop executed only in Processor KSTRIN and only if
!     I have something to receive 
!
      IF (KFPRGPL.GT.0) THEN
         LLGDONE=.FALSE.
         LLWAITRECV=.TRUE.
! from myself i dont want message
         LLWAITRECV(MYPROC)=.FALSE.
         DO WHILE (.NOT.LLGDONE)
!  
! if KSTRIN>KNF some input processors had no fields to send
! ==> only ISTRIN=MIN(KSTRIN,KNF) processors will really send something
!
            ISTRIN=MIN(KSTRIN,KNF)
            LLGDONE=.TRUE.
            DO JA=1,ISTRIN
              IF (LLWAITRECV(JA)) THEN           
!              i will get INUMFI fields from processor JA
                  IF (JA.LT.ISTRIN) THEN
                      INUMFI=ISTA(JA+1)-ISTA(JA)
                  ELSE
                      INUMFI=KNF-ISTA(JA)+1
                  ENDIF
                  IRCV = JA
                  IPARAM =  250
                  ITAG = MTAGDISTGP+IPARAM*NPROC+IRCV
                  LLWAIT = .FALSE.
                  CALL MPE_PROBE(IRCV,ITAG,0,LLWAIT,LLEXIST,IERR)
                  IF ( LLEXIST ) THEN
                    ZFLD = 0.E0
                    ILENB=KFPRGPLX*INUMFI
                    CALL MPE_RECV(ZFLD,ILENB,MREALT,IRCV,ITAG,0,0,0,
     &               ILENR,ISENDER,ITAGR,IERR)
                    IF ( IERR.LT.0 ) THEN
                      CALL ABOR1(' DIWRGRFP: GG ERROR IN MPE_RECV')
                    ENDIF
                    LLWAITRECV(JA)=.FALSE.
! copy zfld to its right place
                    DO JFLD=1,INUMFI
                     DO JPOINT=1,KFPRGPL
                      PREALL(JPOINT,ISTA(JA)+JFLD-1)=
     &                 ZFLD(JPOINT,JFLD)                      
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
      RETURN
      END SUBROUTINE DISGRIDFP
