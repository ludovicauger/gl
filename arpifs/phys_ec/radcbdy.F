      SUBROUTINE RADCBDY(KST,KEND,KLEV,KSPROMA
     &                  ,PSMU0   ,PSHTI
     &                  ,PSLWFC  ,PSSWFC   ,PSFRTH   ,PSFRSO,  PSFRSOD
     &                  ,PSEMIT
     &                  ,PBMU0   ,PBHTI
     &                  ,PBLWFC  ,PBSWFC   ,PBFRTH   ,PBFRSO,  PBFRSOD
     &                  ,PBEMIT  )

!**** *RADCBDY* - EXCHANGE RADIATION COURSE GRID BOUNDARY DATA

!     Purpose.
!     --------
!              EXCHANGE COURSE GRID BOUNDARY DATA FOR RADIATION 
!              INTERPOLATION SCHEME


!**   Interface.
!     ----------
!        *CALL* *RADCBDY( ...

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
!        George Mozdzynski 95-3-10

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
 

      USE PARRINT  , ONLY : JPRADCT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
      USE YOMDIM   , ONLY : NDGENL   ,NDLON
      USE YOMLUN   , ONLY : NULERR
      USE YOMTAG   , ONLY : MTAGRCBDY
      USE YOMMPI   , ONLY : MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB   ,NONL     ,
     &            NPTRFLOFF
      USE YOMPRAD  , ONLY : NRIRINT  ,NRIMAX   ,NRCSNDW  ,NRCSNDE  ,
     &            NRCRCVW  ,NRCRCVE  ,NRCSNDT  ,NRCRCVT  ,NRCRCVWO ,
     &            NRCRCVEO

      IMPLICIT LOGICAL (L)

      REAL PSMU0  (KSPROMA)
     &   , PSHTI  (KSPROMA,KLEV+1)
     &   , PSLWFC (KSPROMA,KLEV+1)
     &   , PSSWFC (KSPROMA,KLEV+1)
     &   , PSFRTH (KSPROMA,KLEV+1)
     &   , PSFRSO (KSPROMA,KLEV+1)
     &   , PSFRSOD(KSPROMA)
     &   , PSEMIT (KSPROMA)

      REAL PBMU0  (JPRADCT,NDGENL)
     &   , PBHTI  (JPRADCT,KLEV+1,NDGENL)
     &   , PBLWFC (JPRADCT,KLEV+1,NDGENL)
     &   , PBSWFC (JPRADCT,KLEV+1,NDGENL)
     &   , PBFRTH (JPRADCT,KLEV+1,NDGENL)
     &   , PBFRSO (JPRADCT,KLEV+1,NDGENL)
     &   , PBFRSOD(JPRADCT,NDGENL)
     &   , PBEMIT (JPRADCT,NDGENL)

      REAL ZBUF((3*(KLEV+1)+7)*JPRADCT*NDGENL)

!     ------------------------------------------------------------------

      IBUFLEN=(3*(KLEV+1)+7)*JPRADCT*NDGENL


! FOR JJPASS=1 SEND TO AND RECEIVE FROM OTHER PROCESSORS
! FOR JJPASS=2 PERFORM BOUNDARY UPDATES THAT REQUIRE DATA FROM THIS PROCESSOR


      DO JJPASS=1,2


! SEND BOUNDARY DATA TO OTHERS


        DO JA=MYSETA-1,MYSETA+1
          IF( JA.LT.1.OR.JA.GT.NPRGPNS ) CYCLE
          IF( JJPASS.EQ.2.AND.JA.NE.MYSETA ) CYCLE
          DO JB=1,NPRGPEW
            IF( JJPASS.EQ.2.AND.JB.NE.MYSETB) CYCLE
            IF( NRCSNDT(JB,JA-MYSETA).EQ.0 )THEN
              CYCLE
            ENDIF
            IPOS=0
            ISND=0

! AVOID SENDING TO SELF (ON JJPASS=1)

            
            IF( .NOT.(JJPASS.EQ.1.AND.JA.EQ.MYSETA.AND.JB.EQ.MYSETB) )
     &       THEN
              IOFF=0
              IBEG=KST
              DO JGL=1,NDGENL

                IF( NONL(NPTRFLOFF+JGL,MYSETB).LT.0 .OR.
     &           NONL(NPTRFLOFF+JGL,MYSETB).GT.NDLON )THEN
                  WRITE(NULERR,'(" RADCBDY : NONL(NPTRFLOFF+JGL,",
     &             "MYSETB) BAD, JGL=",I4," MYSETA=",I4," MYSETB=",I4,
     &             " NONL(NPTRFLOFF+JGL,MYSETB)=",I4)')
     &             JGL, MYSETA, MYSETB, NONL(NPTRFLOFF+JGL,MYSETB)
                  CALL ABOR1(' **RADCBDY** NONL(NPTRFLOFF+JGL,MYSETB'
     &             //') BAD')
                ENDIF

                IF( NONL(NPTRFLOFF+JGL,MYSETB).EQ.0 ) CYCLE

                IEND=IBEG+NONL(NPTRFLOFF+JGL,MYSETB)-1
                IMAX =NRIMAX (JGL,MYSETB)

                DO JWE=1,2
                  IF( JWE.EQ.1 )THEN
                    ICSND=NRCSNDE(JGL,JB,JA-MYSETA)
                    ICOFF=IOFF+IMAX-ICSND
                  ELSE
                    ICSND=NRCSNDW(JGL,JB,JA-MYSETA)
                    ICOFF=IOFF
                  ENDIF
                  ISND=ISND+ICSND
                  DO JL=1,ICSND
                    JL1=JL+ICOFF
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSMU0(JL1        )
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSSWFC(JL1,     1)
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSSWFC(JL1,KLEV+1)
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSLWFC(JL1,     1)
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSLWFC(JL1,KLEV+1)
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSFRSOD(JL1      )
                    IPOS=IPOS+1
                    ZBUF(IPOS)=PSEMIT (JL1      )
                    DO JK=1,KLEV+1
                      IPOS=IPOS+1
                      ZBUF(IPOS)=PSHTI (JL1, JK)
                      IPOS=IPOS+1
                      ZBUF(IPOS)=PSFRSO(JL1, JK)
                      IPOS=IPOS+1
                      ZBUF(IPOS)=PSFRTH(JL1, JK)
                    ENDDO
                  ENDDO
                ENDDO

                IOFF=IOFF+IMAX
                IBEG=IBEG+NONL(NPTRFLOFF+JGL,MYSETB)
              ENDDO
              IF( KEND.NE.IBEG-1 )THEN
                WRITE(NULERR,'(" RADCBDY At 1200 KEND.NE.IBEG-1, KEND=",
     &           I6," IBEG=",I6)') KEND,IBEG
                CALL ABOR1(' **RADCBDY** At 1200 KEND.NE.IBEG-1')
              ENDIF
              IF( IPOS.GT.IBUFLEN )THEN
                WRITE(NULERR,'(" RADCBDY At 1200 IPOS.GT.IBUFLEN,IPOS=",
     &           I6," IBUFLEN=",I6)') IPOS,IBUFLEN
                CALL ABOR1(' **RADCBDY** At 1200 IPOS.GT.IBUFLEN')
              ENDIF
              IF( ISND.NE.NRCSNDT(JB,JA-MYSETA) )THEN
                WRITE(NULERR,'(" RADCBDY At 1200 ISND.NE.NRCSNDT",
     &           " ISND=",I6," JB=",I3," JA=",I3,
     &           " NRCSNDT(JB,JA-MYSETA)=",
     &           I6)') ISND,JB,JA,NRCSNDT(JB,JA-MYSETA)
                CALL ABOR1(' **RADCBDY** At 1200 ISND.NE.NRCSNDT')
              ENDIF

              ITAG=mtagrcbdy+1
              CALL SET2PE(ISEND,JA,JB,0,0)
              IF( JJPASS.EQ.1.AND.IPOS.GT.0 )THEN
                call mpe_send(ZBUF,ipos,mrealt,nprcids(isend),itag,0,0,
     &           0,ierr)
                if (ierr.lt.0) call abor1(' radcbdy : Error in 
     &           mpe_send')
              ENDIF
            ENDIF
          ENDDO
        ENDDO




! RECEIVE BOUNDARY DATA FROM OTHERS


        DO JA=MYSETA-1,MYSETA+1
          IF( JA.LT.1.OR.JA.GT.NPRGPNS ) CYCLE
          IF( JJPASS.EQ.2.AND.JA.NE.MYSETA ) CYCLE
          DO JB=1,NPRGPEW
            IF( JJPASS.EQ.2.AND.JB.NE.MYSETB) CYCLE
            IF( NRCRCVT(JB,JA-MYSETA).EQ.0 )THEN
              CYCLE
            ENDIF
            IPOS=0
            IRCV=0

! AVOID RECEIVING FROM SELF (ON JJPASS=1)

            
            IF( .NOT.(JJPASS.EQ.1.AND.JA.EQ.MYSETA.AND.JB.EQ.MYSETB) )
     &       THEN

              ITAG=mtagrcbdy+1
              CALL SET2PE(IRECV,JA,JB,0,0)
              IF( JJPASS.EQ.1 )THEN
                call mpe_recv(ZBUF,IBUFLEN,mrealt,nprcids(irecv),itag,0,
     &           0,0,ilrecv,ircvid,ircvtg,ierr)
                if (ierr.lt.0) call abor1(' radcbdy : Error in 
     &           mpe_recv')
              ENDIF


              IOFF=0
              IBEG=KST
              DO JGL=1,NDGENL

                IF( NONL(NPTRFLOFF+JGL,MYSETB).LT.0 .OR.
     &           NONL(NPTRFLOFF+JGL,MYSETB).GT.NDLON )THEN
                  WRITE(NULERR,'(" RADCBDY : NONL(NPTRFLOFF+JGL,",
     &             "MYSETB) BAD, JGL=",I4," MYSETA=",I4," MYSETB=",I4,
     &             " NONL(NPTRFLOFF+JGL,MYSETB)=",I4)')
     &             JGL, MYSETA, MYSETB, NONL(NPTRFLOFF+JGL,MYSETB)
                  CALL ABOR1(' **RADCBDY** NONL(NPTRFLOFF+JGL,'
     &             //'MYSETB) BAD')
                ENDIF

                IF( NONL(NPTRFLOFF+JGL,MYSETB).EQ.0 ) CYCLE

                IEND=IBEG+NONL(NPTRFLOFF+JGL,MYSETB)-1
                IMAX =NRIMAX (JGL,MYSETB)

                DO JWE=1,2
                  IF( JWE.EQ.1 )THEN
                    ICRCV=NRCRCVW (JGL,JB,JA-MYSETA)
                    ICOFF=NRCRCVWO(JGL,JB,JA-MYSETA)
                  ELSE
                    ICRCV=NRCRCVE (JGL,JB,JA-MYSETA)
                    ICOFF=NRCRCVEO(JGL,JB,JA-MYSETA)
                  ENDIF
                  IRCV=IRCV+ICRCV
                  DO JL=1,ICRCV
                    JL1=JL+ICOFF
                    IPOS=IPOS+1
                    PBMU0(JL1,        JGL)=ZBUF(IPOS)
                    IPOS=IPOS+1
                    PBSWFC(JL1,     1,JGL)=ZBUF(IPOS)
                    IPOS=IPOS+1
                    PBSWFC(JL1,KLEV+1,JGL)=ZBUF(IPOS)
                    IPOS=IPOS+1
                    PBLWFC(JL1,     1,JGL)=ZBUF(IPOS)
                    IPOS=IPOS+1
                    PBLWFC(JL1,KLEV+1,JGL)=ZBUF(IPOS)
                    IPOS=IPOS+1
                    PBFRSOD(JL1,      JGL)=ZBUF(IPOS)
                    IPOS=IPOS+1
                    PBEMIT (JL1,      JGL)=ZBUF(IPOS)
                    DO JK=1,KLEV+1
                      IPOS=IPOS+1
                      PBHTI (JL1, JK,JGL)=ZBUF(IPOS)
                      IPOS=IPOS+1
                      PBFRSO(JL1, JK,JGL)=ZBUF(IPOS)
                      IPOS=IPOS+1
                      PBFRTH(JL1, JK,JGL)=ZBUF(IPOS)
                    ENDDO
                  ENDDO
                ENDDO

                IOFF=IOFF+IMAX
                IBEG=IBEG+NONL(NPTRFLOFF+JGL,MYSETB)
              ENDDO
              IF( KEND.NE.IBEG-1 )THEN
                WRITE(NULERR,'(" RADCBDY At 2200 KEND.NE.IBEG-1, KEND=",
     &           I6," IBEG=",I6)') KEND,IBEG
                CALL ABOR1(' **RADCBDY** At 2200 KEND.NE.IBEG-1')
              ENDIF
              IF( IPOS.GT.IBUFLEN )THEN
                WRITE(NULERR,'(" RADCBDY At 2200 IPOS.GT.IBUFLEN,IPOS=",
     &           I6," IBUFLEN=",I6)') IPOS,IBUFLEN
                CALL ABOR1(' **RADCBDY** At 2200 IPOS.GT.IBUFLEN')
              ENDIF
              IF( JJPASS.EQ.1 )THEN
                IF( IRCV.NE.NRCRCVT(JB,JA-MYSETA) )THEN
                  WRITE(NULERR,'(" RADCBDY At 2300 IRCV.NE.NRCRCVT",
     &             " IRCV=",I6," JA=",I3," JB=",I3,
     &             " NRCRCVT=",I6)')
     &             IRCV,JA,JB,NRCRCVT(JB,JA-MYSETA)
                  CALL ABOR1(' **RADCBDY** IRCV.NE.NRCRCVT')
                ENDIF
                IF( ILRECV.NE.IPOS )THEN
                  WRITE(NULERR,'(" RADCBDY At 2300 ILRECV.NE.IPOS,",
     &             " ILRECV=",I6," JA=",I3," JB=",I3," IPOS=",I6)')
     &             ILRECV,JA,JB,IPOS
                  CALL ABOR1(' **RADCBDY** ILRECV.NE.IPOS')
                ENDIF
              ENDIF



            ENDIF
          ENDDO
        ENDDO

      ENDDO


! Perform barrier synchronisation to guarantee all processors have
! completed communication

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('RADCBDY: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE RADCBDY
