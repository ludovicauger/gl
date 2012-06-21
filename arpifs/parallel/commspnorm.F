      SUBROUTINE COMMSPNORM(KAUXVAR,LDPRTAL,LDOROG,
     &                      PNVOR  ,PNVORG  ,PMVOR  ,PMVORG,
     &                      PNDIV  ,PNDIVG  ,PMDIV  ,PMDIVG,
     &                      PNKE   ,PNKEG   ,PMKE   ,PMKEG,
     &                      PNTHE  ,PNTHEG  ,PMTHE  ,PMTHEG,
     &                      PNPAS  ,PNPASG  ,PMPAS  ,PMPASG,
     &                      PNSP   ,PNSPG   ,PMSP   ,PMSPG,
     &                      PNSPOR ,PNSPORG ,PMSPOR ,PMSPORG,
     &                      PNAUX  ,PNAUXG  ,PMAUX  ,PMAUXG,
     &                      PNTHEDE,PNTHEDEG,PMTHEDE,PMTHEDEG,
     &                      PNSPDE ,PNSPDEG ,PMSPDE ,PMSPDEG)

!**** *COMMSPNORM* Communicates spectral norm data


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMSPNORM(...)

!        Explicit arguments : KAUXVAR - number of auxilar variables (input)
!        -------------------- LDPRTAL - .T. if highest level output is required (input)
!                             LDOROG  - .T. if orography has to be communicated (input)
!                             PNxxx   - local n wave data   (input)
!                             PNxxxG  - global n wave data  (output)
!                             PMxxx   - local m wave data   (input)
!                             PMxxxG  - global m wave data  (output)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-02-02 
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NSPPR    ,NPROC    ,NPROCA
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NFPP3M   ,NSMAX    ,NUMP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,NPTRMS   ,
     &            NALLMS   ,NUMLL    ,NPTRLL   ,NPSURF   ,NPSP
      USE YOMTAG   , ONLY : MTAGSPNO
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      REAL PNVOR(NFLEVL,NUMP)
      REAL PMVOR(NFLEVL,NUMP)
      REAL PNVORG(NFLEVG,0:NSMAX)
      REAL PMVORG(NFLEVG,0:NSMAX)

      REAL PNDIV(NFLEVL,NUMP)
      REAL PMDIV(NFLEVL,NUMP)
      REAL PNDIVG(NFLEVG,0:NSMAX)
      REAL PMDIVG(NFLEVG,0:NSMAX)

      REAL PNKE(NFLEVL,NUMP)
      REAL PMKE(NFLEVL,NUMP)
      REAL PNKEG(NFLEVG,0:NSMAX)
      REAL PMKEG(NFLEVG,0:NSMAX)

      REAL PNTHE(NFLEVL,NUMP,NFTHER)
      REAL PMTHE(NFLEVL,NUMP,NFTHER)
      REAL PNTHEG(NFLEVG,0:NSMAX,NFTHER)
      REAL PMTHEG(NFLEVG,0:NSMAX,NFTHER)

      REAL PNPAS(NFLEVL,NUMP,NFPASS)
      REAL PMPAS(NFLEVL,NUMP,NFPASS)
      REAL PNPASG(NFLEVG,0:NSMAX,NFPASS)
      REAL PMPASG(NFLEVG,0:NSMAX,NFPASS)

      REAL PNSP(NUMP)
      REAL PMSP(NUMP)
      REAL PNSPG(0:NSMAX)
      REAL PMSPG(0:NSMAX)

      REAL PNSPOR(NUMP)
      REAL PMSPOR(NUMP)
      REAL PNSPORG(0:NSMAX)
      REAL PMSPORG(0:NSMAX)

      REAL PNAUX(NFLEVL,NUMP,KAUXVAR)
      REAL PMAUX(NFLEVL,NUMP,KAUXVAR)
      REAL PNAUXG(NFLEVG,0:NSMAX,KAUXVAR)
      REAL PMAUXG(NFLEVG,0:NSMAX,KAUXVAR)

      REAL PNTHEDE(NFLEVL,NUMP,NFTHER)
      REAL PMTHEDE(NFLEVL,NUMP,NFTHER)
      REAL PNTHEDEG(NFLEVG,0:NSMAX,NFTHER)
      REAL PMTHEDEG(NFLEVG,0:NSMAX,NFTHER)

      REAL PNSPDE(NUMP)
      REAL PMSPDE(NUMP)
      REAL PNSPDEG(0:NSMAX)
      REAL PMSPDEG(0:NSMAX)

      REAL ZSENDBUF(((3+2*NFTHER+NFPASS+NFPP3M+1)*NFLEVL+3*NPSP)*NUMP)
      REAL ZRECVBUF(((3+2*NFTHER+NFPASS+NFPP3M+1)*NFLEVG+3)*(NSMAX+1))
      INTEGER :: IADDTAG=0

      IBUFLENS=SIZE(ZSENDBUF)
      IBUFLENR=SIZE(ZRECVBUF)

      IOMASTER=MIN(NPROC,1)
      ITAG = MTAGSPNO+IADDTAG
      IADDTAG=MOD(IADDTAG+1,100)

! ------------------------------------------------------------------

!     1.    Shift N-fields from 1..NUMP to 0..NSMAX
!           ---------------------------------------

      IF (NPROC.EQ.1.AND.NSPPR.GE.2) THEN
        PNVORG(:,0:NSMAX) = PNVOR(:,1:NUMP)
        PNDIVG(:,0:NSMAX) = PNDIV(:,1:NUMP)
        PNKEG(:,0:NSMAX) = PNKE(:,1:NUMP)
        IF (NFTHER.GT.0) THEN
          PNTHEG(:,0:NSMAX,:) = PNTHE(:,1:NUMP,:)
        ENDIF
        IF (NFPASS.GT.0) THEN
          PNPASG(:,0:NSMAX,:) = PNPAS(:,1:NUMP,:)
        ENDIF
        IF (KAUXVAR.GT.0) THEN
          PNAUXG(:,0:NSMAX,:) = PNAUX(:,1:NUMP,:)
        ENDIF
        PNSPG(0:NSMAX) = PNSP(1:NUMP)
        IF (LDOROG) PNSPORG(0:NSMAX) = PNSPOR(1:NUMP)
        IF (LDPRTAL) THEN
          IF (NFTHER.GT.0) THEN
            PNTHEDEG(:,0:NSMAX,:) = PNTHEDE(:,1:NUMP,:)
          ENDIF
          PNSPDEG(0:NSMAX) = PNSPDE(1:NUMP)
        ENDIF
      ENDIF

! ------------------------------------------------------------------

!     2.    Send local data to the IOMASTER PE
!           ----------------------------------

      ISZSP = SIZE(PMVOR) 

      IOFF = 0
      ZSENDBUF(IOFF+1:IOFF+ISZSP) =
     & RESHAPE(PMVOR,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZSP)))
      IOFF = IOFF+ISZSP

      ZSENDBUF(IOFF+1:IOFF+ISZSP) =
     & RESHAPE(PMDIV,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZSP)))
      IOFF = IOFF+ISZSP

      ZSENDBUF(IOFF+1:IOFF+ISZSP) =
     & RESHAPE(PMKE,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZSP)))
      IOFF = IOFF+ISZSP

      IF (NFTHER.GT.0) THEN
        ISZTHE = SIZE(PMTHE)
        ZSENDBUF(IOFF+1:IOFF+ISZTHE) =
     &  RESHAPE(PMTHE,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZTHE)))
        IOFF = IOFF+ISZTHE
      ENDIF

      IF (NFPASS.GT.0) THEN
        ISZPAS = SIZE(PMPAS)
        ZSENDBUF(IOFF+1:IOFF+ISZPAS) =
     &   RESHAPE(PMPAS,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZPAS)))
        IOFF = IOFF+ISZPAS
      ENDIF

      IF (KAUXVAR.GT.0) THEN
        ISZAUX = SIZE(PMAUX)
        ZSENDBUF(IOFF+1:IOFF+ISZAUX) =
     &   RESHAPE(PMAUX,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZAUX)))
        IOFF = IOFF+ISZAUX
      ENDIF

      IF (NPSP.EQ.1) THEN
        ISZPS = SIZE(PMSP)
        ZSENDBUF(IOFF+1:IOFF+ISZPS) =
     &   RESHAPE(PMSP,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZPS)))
        IOFF = IOFF+ISZPS
      ENDIF

      IF (NPSP.EQ.1.AND.LDOROG) THEN
        ISZPSOR = SIZE(PMSPOR)
        ZSENDBUF(IOFF+1:IOFF+ISZPSOR) =
     &   RESHAPE(PMSPOR,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZPSOR)))
        IOFF = IOFF+ISZPSOR
      ENDIF

      IF (LDPRTAL) THEN
        IF (NFTHER.GT.0) THEN
          ISZTHE = SIZE(PMTHEDE)
          ZSENDBUF(IOFF+1:IOFF+ISZTHE) =
     &    RESHAPE(PMTHEDE,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZTHE)))
          IOFF = IOFF+ISZTHE
        ENDIF

        IF (NPSP.EQ.1) THEN
          ISZPS = SIZE(PMSPDE)
          ZSENDBUF(IOFF+1:IOFF+ISZPS) =
     &     RESHAPE(PMSPDE,SHAPE(ZSENDBUF(IOFF+1:IOFF+ISZPS)))
          IOFF = IOFF+ISZPS
        ENDIF
      ENDIF

      ISTOTAL=IOFF

      IF (ISTOTAL.GT.IBUFLENS) CALL ABOR1(' COMMSPNORM : SEND BUFFER '
     &    // 'TOO SMALL ')
      IF (NPROC.GT.1.AND.MYPROC.NE.IOMASTER) THEN
        CALL MPE_SEND(ZSENDBUF,ISTOTAL,MREALT,NPRCIDS(IOMASTER),ITAG,0,
     &                0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' COMMSPNORM : ERROR IN MPE_SEND')
      ENDIF

! ------------------------------------------------------------------

!     3.    Receive and store data in global version. Local data 
!           is treated as if it was received from another PE
!           ------------------------------------------------

      IF (MYPROC.EQ.IOMASTER) THEN
        DO JROF=1,NPROC
          IF (JROF.EQ.IOMASTER) THEN
            ZRECVBUF(1:ISTOTAL)=ZSENDBUF(1:ISTOTAL)
            IRECVID=MYPROC
            IMSGLEN=ISTOTAL
          ELSE
            CALL MPE_RECV(ZRECVBUF,IBUFLENR,MREALT,-1,ITAG,0,0,0,
     &        IMSGLEN,IRECVID,ITAGR,IERR)
            IF (IERR.LT.0) CALL ABOR1(' COMMSPNORM : ERROR IN MPE_RECV')
          ENDIF

          IRECVSETA=MOD(IRECVID-1,NPROCA)+1
          IRECVSETB=(IRECVID-1)/NPROCA+1
          IRECVLEV=NUMLL(IRECVSETB)
          IRECVNUMP=NUMPP(IRECVSETA)
          LLHASPS=NPSURF(IRECVSETB).EQ.1

          ISTLEV=NPTRLL(IRECVSETB)
          ISZSPR=IRECVLEV*IRECVNUMP

          IOFFVOR =  0
          IOFFDIV = IOFFVOR+IRECVLEV*IRECVNUMP
          IOFFKE  = IOFFDIV+IRECVLEV*IRECVNUMP
          IOFFTHE = IOFFKE+IRECVLEV*IRECVNUMP
          IOFFPAS = IOFFTHE+IRECVLEV*IRECVNUMP*NFTHER
          IOFFAUX = IOFFPAS+IRECVLEV*IRECVNUMP*NFPASS
          IOFFSP  = IOFFAUX+IRECVLEV*IRECVNUMP*KAUXVAR
          IF (LDOROG) THEN
            IOFFSPOR = IOFFSP+IRECVNUMP*NPSURF(IRECVSETB)
          ELSE
            IOFFSPOR  = IOFFSP
          ENDIF
          IF (LDPRTAL) THEN
            IOFFTHEDE = IOFFSPOR+IRECVNUMP*NPSURF(IRECVSETB)
            IOFFSPDE  = IOFFTHEDE+IRECVLEV*IRECVNUMP*NFTHER
            ITOTAL    = IOFFSPDE+IRECVNUMP*NPSURF(IRECVSETB)
          ELSE
            ITOTAL    = IOFFSPOR+IRECVNUMP*NPSURF(IRECVSETB)
          ENDIF

          IF (IMSGLEN.NE.ITOTAL) THEN
            WRITE(NULOUT,*) ' COMMSPNORM : IMSGLEN, IEXPECTED', IMSGLEN,
     &         ITOTAL
            CALL ABOR1('COMMSPNORM : '//
     &         ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
          ENDIF

          DO JMLOC=1,IRECVNUMP
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            DO JL=1,IRECVLEV
              ILEV=ISTLEV+JL-1
              PMVORG(ILEV,IM)=ZRECVBUF(IOFFVOR+(JMLOC-1)*IRECVLEV+JL)
              PMDIVG(ILEV,IM)=ZRECVBUF(IOFFDIV+(JMLOC-1)*IRECVLEV+JL)
              PMKEG (ILEV,IM)=ZRECVBUF(IOFFKE +(JMLOC-1)*IRECVLEV+JL)
              DO JF=1,NFTHER
                PMTHEG(ILEV,IM,JF)=ZRECVBUF(IOFFTHE+(JF-1)*
     &                      IRECVLEV*IRECVNUMP+(JMLOC-1)*IRECVLEV+JL)
              ENDDO
              DO JF=1,NFPASS
                PMPASG(ILEV,IM,JF)=ZRECVBUF(IOFFPAS+(JF-1)*
     &                      IRECVLEV*IRECVNUMP+(JMLOC-1)*IRECVLEV+JL)
              ENDDO
              DO JF=1,KAUXVAR
                PMAUXG(ILEV,IM,JF)=ZRECVBUF(IOFFAUX+(JF-1)*
     &                      IRECVLEV*IRECVNUMP+(JMLOC-1)*IRECVLEV+JL)
              ENDDO
            ENDDO
            IF (LLHASPS) THEN
              PMSPG(IM) = ZRECVBUF(IOFFSP+JMLOC)
            ENDIF
            IF (LLHASPS.AND.LDOROG) THEN
              PMSPORG(IM) = ZRECVBUF(IOFFSPOR+JMLOC)
            ENDIF
          ENDDO
          IF (LDPRTAL) THEN
            DO JMLOC=1,IRECVNUMP
              IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
              DO JL=1,IRECVLEV
                ILEV=ISTLEV+JL-1
                DO JF=1,NFTHER
                  PMTHEDEG(ILEV,IM,JF)=ZRECVBUF(IOFFTHEDE+(JF-1)*
     &                        IRECVLEV*IRECVNUMP+(JMLOC-1)*IRECVLEV+JL)
                ENDDO
              ENDDO
              IF (LLHASPS) THEN
                PMSPDEG(IM) = ZRECVBUF(IOFFSPDE+JMLOC)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE COMMSPNORM
