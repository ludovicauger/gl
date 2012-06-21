      SUBROUTINE RADCLB(KLEV   ,KRLON  ,KRLONR ,KSPROMA
     &                 ,LDIR
!------------------------               
     &                 ,PSALD  ,PSALP  ,PSALTE ,PSMU0  ,PSTS   ,PSSLM
     &                 ,PSHPR  ,PSHTI  ,PSAER  ,PSCLC  ,PSIWA  ,PSLWA
     &                 ,PSDP   ,PSOZ   ,PSPR   ,PSQS   ,PSTI   
     &                 ,PSWV   ,PSTRSO ,PSLWFC
     &                 ,PSSWFC ,PSFRTH ,PSFRSO ,PSFRSOD)

!**** *RADCLB* - LOAD BALANCE RADIATION COARSE GRID POINTS

!     Purpose.
!     --------
!              LOAD BALANCE RADIATION COARSE GRID POINTS WHEN LRADLB
!              IS TRUE AND NRINT>1.


!**   Interface.
!     ----------
!        *CALL* *RADCLB( ...

!        Explicit arguments : 
!        --------------------

!        Implicit arguments :
!        --------------------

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
!        George Mozdzynski 95-4-3

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
 

      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMTAG   , ONLY : MTAGRCLB
      USE YOMMPI   , ONLY : MREALT
      USE YOMMP    , ONLY : NPRCIDS
      USE YOMPRAD  , ONLY : NRIMAXT  ,NRIMAXLT ,NRLPRCS  ,NRIMAXLA ,
     &            NRIMAXLB ,NRIMAXLN

      IMPLICIT LOGICAL (L)

      LOGICAL LDIR

      REAL PSALD  (KSPROMA,2)
     &   , PSALP  (KSPROMA,2)
     &   , PSALTE (KSPROMA)
     &   , PSMU0  (KSPROMA)
     &   , PSTS   (KSPROMA)
!------------------------               
     &   , PSSLM  (KSPROMA)
     &   , PSHPR  (KSPROMA,KLEV+1)
     &   , PSHTI  (KSPROMA,KLEV+1)
     &   , PSAER  (KSPROMA,KLEV,5)
     &   , PSCLC  (KSPROMA,KLEV)
     &   , PSIWA  (KSPROMA,KLEV)
     &   , PSLWA  (KSPROMA,KLEV)
     &   , PSDP   (KSPROMA,KLEV)
     &   , PSOZ   (KSPROMA,KLEV)
     &   , PSPR   (KSPROMA,KLEV)
     &   , PSQS   (KSPROMA,KLEV)
     &   , PSTI   (KSPROMA,KLEV)
     &   , PSWV   (KSPROMA,KLEV)
     &   , PSTRSO (KSPROMA,KLEV+1)
     &   , PSLWFC (KSPROMA,KLEV+1)
     &   , PSSWFC (KSPROMA,KLEV+1)
     &   , PSFRTH (KSPROMA,KLEV+1)
     &   , PSFRSO (KSPROMA,KLEV+1)
     &   , PSFRSOD(KSPROMA)

      REAL ZBUF( IABS(NRIMAXT-NRIMAXLT)*(9+14*KLEV+7*(KLEV+1)) )

!     ------------------------------------------------------------------


      IBUFLEN=SIZE(ZBUF)

! SIMPLE CONFIDENCE TEST

      IF( KRLON.NE.NRIMAXT )THEN
        WRITE(NULOUT,'(" RADCLB AT 100, INTERNAL ERROR 1",
     &   " KRLON=",I6," NRIMAXT=",I6)') KRLON,NRIMAXT
        CALL ABOR1(' **RADCLB** AT 100, INTERNAL ERROR 1')
      ENDIF
      IF( NRIMAXT.EQ.NRIMAXLT .AND. NRLPRCS.GT.0 )THEN
        WRITE(NULOUT,'(" RADCLB AT 100, INTERNAL ERROR 2",
     &   " NRIMAXT=",I6," NRLPRCS=",I6)') NRIMAXT,NRLPRCS
        CALL ABOR1(' **RADCLB** AT 100, INTERNAL ERROR 2')
      ENDIF

! TEST IF NO LOAD BALANCING REQUIRED FOR THIS PROCESSOR

      IF( NRIMAXT.EQ.NRIMAXLT )THEN
        KRLONR=NRIMAXT
        GOTO 900
      ENDIF


! DETERMINE WHETHER WE ARE LOAD-BALANCING OR RESTORING


      IF( LDIR )THEN

! *************************
! * WE ARE LOAD-BALANCING *
! *************************

! ARE WE A SENDER

        IF( NRIMAXT.GT.NRIMAXLT )THEN
          KRLONR=NRIMAXLT
          IRLONI=NRIMAXLT+1
          DO JJP=1,NRLPRCS
            IPOS=0
            IBEG=IRLONI
            IEND=IRLONI+NRIMAXLN(JJP)-1
            DO JL=IBEG,IEND
              IPOS=IPOS+1
              ZBUF(IPOS)=PSALD (JL,1)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSALD (JL,2)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSALP (JL,1)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSALP (JL,2)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSALTE(JL)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSMU0 (JL)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSTS  (JL)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSFRSOD(JL)
!------------------------               
              IPOS=IPOS+1
              ZBUF(IPOS)=PSSLM (JL)
            ENDDO
            DO JK=1,KLEV
              DO JL=IBEG,IEND
                IPOS=IPOS+1
                ZBUF(IPOS)=PSCLC (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSIWA (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSLWA (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSDP  (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSOZ  (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSPR  (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSQS  (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSTI  (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSWV  (JL,JK)
              ENDDO
            ENDDO
            DO JN=1,5
              DO JK=1,KLEV
                DO JL=IBEG,IEND
                  IPOS=IPOS+1
                  ZBUF(IPOS)=PSAER (JL,JK,JN)
                ENDDO
              ENDDO
            ENDDO
            DO JK=1,KLEV+1
              DO JL=IBEG,IEND
                IPOS=IPOS+1
                ZBUF(IPOS)=PSHPR (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSHTI (JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSTRSO(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSLWFC(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSSWFC(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSFRTH(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSFRSO(JL,JK)
              ENDDO
            ENDDO
            IF( IPOS.GT.IBUFLEN )THEN
              WRITE(NULOUT,'(" RADCLB At 180 IPOS.GT.IBUFLEN,IPOS=",
     &         I6," IBUFLEN=",I6)') IPOS,IBUFLEN
              CALL ABOR1(' **RADCLB** At 180 IPOS.GT.IBUFLEN')
            ENDIF
            ITAG=mtagrclb+1
            ISEND=(NRIMAXLB(JJP)-1)*NPROCA+NRIMAXLA(JJP)
            call mpe_send(ZBUF,ipos,mrealt,nprcids(isend),itag,0,0,
     &       0,ierr)
            if (ierr.lt.0) call abor1(' radclb : Error in mpe_send')
            IRLONI=IRLONI+NRIMAXLN(JJP)
          ENDDO
        ENDIF

! ARE WE A RECEIVER

        IF( NRIMAXT.LT.NRIMAXLT )THEN
          KRLONR=NRIMAXLT
          IRLONI=NRIMAXT+1
          DO JJP=1,NRLPRCS
            ITAG=mtagrclb+1
            IRECV=(NRIMAXLB(JJP)-1)*NPROCA+NRIMAXLA(JJP)
            call mpe_recv(ZBUF,IBUFLEN,mrealt,nprcids(irecv),itag,0,
     &       0,0,ilrecv,ircvid,ircvtg,ierr)
            if (ierr.lt.0) call abor1(' radclb : Error in mpe_recv')
            IF( ILRECV.EQ.0 .OR.
     &       IRCVID.NE.nprcids(IRECV) .OR.
     &       IRCVTG.NE.ITAG )THEN
              WRITE(NULOUT,'(" RADCLB AT 200, ERROR IN RCV, ILRECV="
     &         ,I6," IRCVID=",I6," IRCVTG=",I6)')
              CALL ABOR1(' **RADCLB** AT 200, ERROR IN RCV')
            ENDIF
            IPOS=0
            IBEG=IRLONI
            IEND=IRLONI+NRIMAXLN(JJP)-1
            DO JL=IBEG,IEND
              IPOS=IPOS+1
              PSALD (JL,1)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSALD (JL,2)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSALP (JL,1)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSALP (JL,2)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSALTE(JL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSMU0 (JL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSTS  (JL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSFRSOD(JL)=ZBUF(IPOS)
!------------------------               
              IPOS=IPOS+1
              PSSLM (JL)=ZBUF(IPOS)
            ENDDO
            DO JK=1,KLEV
              DO JL=IBEG,IEND
                IPOS=IPOS+1
                PSCLC (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSIWA (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSLWA (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSDP  (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSOZ  (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSPR  (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSQS  (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSTI  (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSWV  (JL,JK)=ZBUF(IPOS)
              ENDDO
            ENDDO
            DO JN=1,5
              DO JK=1,KLEV
                DO JL=IBEG,IEND
                  IPOS=IPOS+1
                  PSAER (JL,JK,JN)=ZBUF(IPOS)
                ENDDO
              ENDDO
            ENDDO
            DO JK=1,KLEV+1
              DO JL=IBEG,IEND
                IPOS=IPOS+1
                PSHPR (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSHTI (JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSTRSO(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSLWFC(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSSWFC(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSFRTH(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSFRSO(JL,JK)=ZBUF(IPOS)
              ENDDO
            ENDDO
            IF( IPOS.NE.ILRECV )THEN
              WRITE(NULOUT,'(" RADCLB AT 280, ERROR IN RCV, IPOS=",
     &         I6," ILRECV=",I6)') IPOS,ILRECV
              CALL ABOR1(' **RADCLB** AT 280, ERROR IN RCV')
            ENDIF
            IRLONI=IRLONI+NRIMAXLN(JJP)
          ENDDO
        ENDIF

      ELSE

! ********************
! * WE ARE RESTORING *
! ********************

! ARE WE A SENDER

        IF( NRIMAXT.LT.NRIMAXLT )THEN
          IRLONI=NRIMAXT+1
          DO JJP=1,NRLPRCS
            IPOS=0
            IBEG=IRLONI
            IEND=IRLONI+NRIMAXLN(JJP)-1
            DO JL=IBEG,IEND
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSALD (JL,1)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSALD (JL,2)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSALP (JL,1)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSALP (JL,2)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSALTE(JL)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSMU0 (JL)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSTS  (JL)
              IPOS=IPOS+1
              ZBUF(IPOS)=PSFRSOD(JL)
!------------------------               
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSSLM (JL)
            ENDDO
!              DO 330 JK=1,KLEV
!              DO 320 JL=IBEG,IEND
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSCLC (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSIWA (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSLWA (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSDP  (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSOZ  (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSPR  (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSQS  (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSTI  (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSWV  (JL,JK)
!320           CONTINUE
!330           CONTINUE
!              DO 360 JN=1,5
!              DO 350 JK=1,KLEV
!              DO 340 JL=IBEG,IEND
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSAER (JL,JK,JN)
!340           CONTINUE
!350           CONTINUE
!360           CONTINUE
            DO JK=1,KLEV+1
              DO JL=IBEG,IEND
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSHPR (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSHTI (JL,JK)
!              IPOS=IPOS+1
!              ZBUF(IPOS)=PSTRSO(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSLWFC(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSSWFC(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSFRTH(JL,JK)
                IPOS=IPOS+1
                ZBUF(IPOS)=PSFRSO(JL,JK)
              ENDDO
            ENDDO
            IF( IPOS.GT.IBUFLEN )THEN
              WRITE(NULOUT,'(" RADCLB At 380 IPOS.GT.IBUFLEN,IPOS=",
     &         I6," IBUFLEN=",I6)') IPOS,IBUFLEN
              CALL ABOR1(' **RADCLB** At 380 IPOS.GT.IBUFLEN')
            ENDIF
            ITAG=mtagrclb+2
            ISEND=(NRIMAXLB(JJP)-1)*NPROCA+NRIMAXLA(JJP)
            call mpe_send(ZBUF,ipos,mrealt,nprcids(isend),itag,0,0,
     &       0,ierr)
            if (ierr.lt.0) call abor1(' radclb : Error in mpe_send')
            IRLONI=IRLONI+NRIMAXLN(JJP)
          ENDDO
        ENDIF

! ARE WE A RECEIVER

        IF( NRIMAXT.GT.NRIMAXLT )THEN
          IRLONI=NRIMAXLT+1
          DO JJP=1,NRLPRCS
            ITAG=mtagrclb+2
            IRECV=(NRIMAXLB(JJP)-1)*NPROCA+NRIMAXLA(JJP)
            call mpe_recv(ZBUF,IBUFLEN,mrealt,nprcids(irecv),itag,0,
     &       0,0,ilrecv,ircvid,ircvtg,ierr)
            if (ierr.lt.0) call abor1(' radclb : Error in mpe_recv')
            IF( ILRECV.EQ.0 .OR.
     &       IRCVID.NE.nprcids(IRECV) .OR.
     &       IRCVTG.NE.ITAG )THEN
              WRITE(NULOUT,'(" RADCLB AT 400, ERROR IN RCV, ILRECV="
     &         ,I6," IRCVID=",I6," IRCVTG=",I6)')
              CALL ABOR1(' **RADCLB** AT 400, ERROR IN RCV')
            ENDIF
            IPOS=0
            IBEG=IRLONI
            IEND=IRLONI+NRIMAXLN(JJP)-1
            DO JL=IBEG,IEND
!              IPOS=IPOS+1
!              PSALD (JL,1)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSALD (JL,2)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSALP (JL,1)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSALP (JL,2)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSALTE(JL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSMU0 (JL)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSTS  (JL)=ZBUF(IPOS)
              IPOS=IPOS+1
              PSFRSOD(JL)=ZBUF(IPOS)
!------------------------               
!              IPOS=IPOS+1
!              PSSLM (JL)=ZBUF(IPOS)
            ENDDO
!              DO 430 JK=1,KLEV
!              DO 420 JL=IBEG,IEND
!              IPOS=IPOS+1
!              PSCLC (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSIWA (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSLWA (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSDP  (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSOZ  (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSPR  (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSQS  (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSTI  (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSWV  (JL,JK)=ZBUF(IPOS)
!420           CONTINUE
!430           CONTINUE
!              DO 460 JN=1,5
!              DO 450 JK=1,KLEV
!              DO 440 JL=IBEG,IEND
!              IPOS=IPOS+1
!              PSAER (JL,JK,JN)=ZBUF(IPOS)
!440           CONTINUE
!450           CONTINUE
!460           CONTINUE
            DO JK=1,KLEV+1
              DO JL=IBEG,IEND
!              IPOS=IPOS+1
!              PSHPR (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSHTI (JL,JK)=ZBUF(IPOS)
!              IPOS=IPOS+1
!              PSTRSO(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSLWFC(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSSWFC(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSFRTH(JL,JK)=ZBUF(IPOS)
                IPOS=IPOS+1
                PSFRSO(JL,JK)=ZBUF(IPOS)
              ENDDO
            ENDDO
            IF( IPOS.NE.ILRECV )THEN
              WRITE(NULOUT,'(" RADCLB AT 480, ERROR IN RCV, IPOS=",
     &         I6," ILRECV=",I6)') IPOS,ILRECV
              CALL ABOR1(' **RADCLB** AT 480, ERROR IN RCV')
            ENDIF
            IRLONI=IRLONI+NRIMAXLN(JJP)
          ENDDO
        ENDIF

      ENDIF


! Perform barrier synchronisation to guarantee all processors have
! completed communication

 900  CONTINUE
      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('RADCLB: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE RADCLB
