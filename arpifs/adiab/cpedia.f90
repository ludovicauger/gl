      SUBROUTINE CPEDIA(KPROMA,KIDIA,KFDIA,LDFSTEP,LDMLPP,LDRSACC
     & , PFPLCL ,PFPLCN ,PFPLSL ,PFPLSN
     & , PFRSO  ,PFRSOD ,PFRTH  ,PFRTHD
     & , PDIFTS ,PDIFTQ ,PSTRTU ,PSTRTV
     & , PFCLL  ,PFCLN  ,PTCLS
     & , PVDIS  ,PVDISG ,PUSTRG
     & , PVSTRG ,PRUISS ,PRUISP
     & , PRESH  ,PRESF  ,PDELP
     & , PT     ,PQ     ,PO3    ,PL     ,PI     ,POROG  
     & , PDLSP  ,PDCP   ,PDSF   ,PDBLD
     & , PDSSHF ,PDSLHF ,PDMSL
     & , PDSSR  ,PDSTR  ,PDSSRD ,PDSTRD ,PDTSR  ,PDTTR  
     & , PDEWSS ,PDNSSS ,PDE    ,PDLGWS 
     & , PDMGWS ,PDGWD  ,PDMX2T ,PDMN2T ,PDRO  
     & , PDCSF  ,PDLSSF 
     & , PDIEWSS,PDINSSS,PDISSHF,PDIE   ,PDTCW  ,PDTCWV,PDTCO3)

!**** *CPEDIA* - DIAGNOSTIC FIELDS FROM ECMWF PHYSICS

!     Purpose.
!     --------

!           COMPUTE THE DIAGNOSTIC FIELDS FOR FROM ECMWF PHYSICS.

!**   Interface.
!     ----------
!        *CALL* *CPEDIA(...)*

!        Explicit arguments :
!        --------------------
!        KPROMA   : dimension
!        KIDIA    : start of horizontal loop
!        KFDIA    : end of horizontal loop
!        LDFSTEP  : .true. if first step
!        LDMLPP   : .true. if first step after a write-out
!        LDRSACC  : .true. to reset accumulated fluxes at PP time
! Inputs for CPEDIA = outputs from APLPAR (same names as in APLPAR):

!        PFPLCL   : convective precipitation as rain.
!        PFPLCN   : convective precipitation as snow.
!        PFPLSL   : stratiform precipitation as rain.
!        PFPLSN   : stratiform precipitation as snow.
!        PFRSO    : shortwave radiative flux.
!        PFRTH    : longwave radiative flux.
!        PFRSOD   : downward shortwave radiative flux at surface.
!        PFRTHD   : downward longwave radiative flux at surface.
!        PDIFTS   : sensible heat flux from vertical diffusion
!        PDIFTQ   : moisture flux from vertical diffusion
!        PSTRTU   : flux of u momentum from vertical diffusion
!        PSTRTV   : flux of v momentum from vertical diffusion
!        PFCLL    : latent heat flux corresponding to evaporation   
!        PFCLN    : latent heat flux corresponding to sublimation    
!        PTCLS    : temperature at 2 meters (diagnostic).
!        PRESH    : half level pressure
!        PRESF    : full level pressure
!        PDELP    : pressure difference across layers
!        PT       : temperature
!        PQ       : Q
!        PO3      : ozone mixing ratio
!        PL       : Cloud liquid water
!        PI       : Cloud ice
!        POROG    : orography

!        PDLSP    : large scale precipitation             (output)
!        PDCP     : convective precipitation              (output)
!        PDSF     : snow fall                             (output)
!        PDBLD    : boundary layer dissipitaion           (output)
!        PDSSHF   : surface sensible heat flux            (output)
!        PDSLHF   : surface latent heat flux              (output)
!        PDMSL    : mean sea level pressure               (output)
!        PDSSR    : surface solar radiation               (output)
!        PDSTR    : surface thermal radiation             (output)
!        PDSSRD   : surface solar radiation downwards     (output)
!        PDSTRD   : surface thermal radiation downwards   (output)
!        PDTSR    : top solar radiation                   (output)
!        PDTTR    : top thermal radiation                 (output)
!        PDEWSS   : U-sterss                              (output)
!        PDNSSS   : V-stress                              (output)
!        PDE      : evaporation                           (output)
!        PDLGWS   : lat. comp. of gravity wave stress     (output)
!        PDMGWS   : mer. comp. of gravity wave stress     (output)
!        PDGWD    : gravity wave dissipation              (output)
!        PDMX2T   : max temp. at 2 m since prev. p.p.     (output)
!        PDMN2T   : min temp. at 2 m since prev. p.p.     (output)
!        PDRO     : runoff                                (output)
!        PDCSF    ; convective snow fall                  (output)
!        PDLSSF   : large scale snow fall                 (output)
!        PDIE     : instantaneous water vapour flux over  (output)
!                   liquid water (or wet soil)         
!        PDISSHF  : instantaneous sensible heat flux at   (output)
!                   surface level.
!        PDIEWSS  : instantaneous surface u-stress        (output) 
!        PDINSSS  : instantaneous surface v-stress        (output)
!        PDTCW    : total column water (all phases)       (output)
!        PDTCWV   : total column water vapour             (output)
!        PDTCO3   : total column ozone                    (output)


!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        M. Hamrud    ECMWF

!     Modifications.
!     --------------
!      Original     : 93-02-15
!      Modification : 93-06-01 M.Hamrud (Runoff fields)
!      Modification : 93-09-15 M.Hamrud/P.Viterbo (more fields)
!      Modification : 94-04-26 M.Hamrud (max and min temp. mod.)
!      Modification : 96-06-04 D.Dent   (reset accumulated fluxes)

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG ,LGPO3 ,LGPL ,LGPI     
      USE YOMDYN   , ONLY : TSTEP
      USE YOMSTA   , ONLY : NLEXTRAP
      USE YOMPPC   , ONLY : M2DGGP ,NO2DGG

      IMPLICIT LOGICAL (L)

      REAL PFPLCL(KPROMA,0:NFLEVG)
      REAL PFPLCN(KPROMA,0:NFLEVG), PFPLSL(KPROMA,0:NFLEVG)
      REAL PFPLSN(KPROMA,0:NFLEVG)
      REAL PFRSO (KPROMA,0:NFLEVG), PFRSOD(KPROMA)
      REAL PFRTH (KPROMA,0:NFLEVG), PFRTHD(KPROMA)
      REAL PDIFTS(KPROMA,0:NFLEVG), PDIFTQ(KPROMA,0:NFLEVG)
      REAL PSTRTU(KPROMA,0:NFLEVG), PSTRTV(KPROMA,0:NFLEVG)
      REAL PVDIS (KPROMA)
      REAL PVDISG(KPROMA),PUSTRG(KPROMA),PVSTRG(KPROMA)
      REAL PTCLS (KPROMA)
      REAL PRUISS(KPROMA)
      REAL PRUISP(KPROMA)
      REAL PFCLL (KPROMA),PFCLN (KPROMA)
      REAL PRESH (KPROMA,0:NFLEVG),PRESF(KPROMA,NFLEVG)
      REAL PDELP (KPROMA,0:NFLEVG+1)
      REAL PT    (KPROMA,NFLEVG)  ,POROG(KPROMA)
      REAL PQ    (KPROMA,NFLEVG)  ,PO3   (KPROMA,NFLEVG)
      REAL PL    (KPROMA,NFLEVG)  ,PI    (KPROMA,NFLEVG)  

      REAL PDLSP  (KPROMA),PDCP   (KPROMA),PDSF   (KPROMA)
      REAL PDBLD  (KPROMA),PDSSHF (KPROMA),PDSLHF (KPROMA)
      REAL PDMSL  (KPROMA)
      REAL PDSSR  (KPROMA),PDSTR  (KPROMA),PDTSR  (KPROMA)
      REAL PDSSRD (KPROMA),PDSTRD (KPROMA)
      REAL PDTTR  (KPROMA),PDEWSS (KPROMA),PDNSSS (KPROMA)
      REAL PDE    (KPROMA)
      REAL PDLGWS (KPROMA)
      REAL PDMGWS (KPROMA),PDGWD  (KPROMA),PDMX2T (KPROMA)
      REAL PDMN2T (KPROMA),PDRO   (KPROMA)
      REAL PDCSF  (KPROMA),PDLSSF (KPROMA),PDIE   (KPROMA)
      REAL PDISSHF(KPROMA),PDIEWSS(KPROMA),PDINSSS(KPROMA)
      REAL PDTCW  (KPROMA),PDTCWV (KPROMA),PDTCO3 (KPROMA)

      REAL ZTB    (KPROMA),ZPRESBH(KPROMA),ZPRESBF(KPROMA)
      REAL ZTSTAR (KPROMA),ZT0    (KPROMA)
      REAL ZWCH   (KPROMA,0:NFLEVG)
      REAL ZWVLI  (KPROMA,NFLEVG)

!     ------------------------------------------------------------------

!*       1.    COMPUTE DIAGNOSTIC QUANTITIES.
!              ------------------------------


!*       1.1  ACCUMULATED FIELDS

      IF(LDRSACC.AND.(LDFSTEP.OR.LDMLPP)) THEN
!        reset accumulated fluxes
        DO JROF=KIDIA,KFDIA
          PDCP  (JROF)=(PFPLCL(JROF,NFLEVG)+PFPLCN(JROF,NFLEVG))*TSTEP
          PDLSP (JROF)=(PFPLSL(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*TSTEP
          PDSF  (JROF)=(PFPLCN(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*TSTEP
          PDCSF (JROF)= PFPLCN(JROF,NFLEVG)*TSTEP
          PDLSSF(JROF)= PFPLSN(JROF,NFLEVG)*TSTEP
          PDSLHF(JROF)=(PFCLL (JROF)+PFCLN(JROF))*TSTEP
          PDSSHF(JROF)= PDIFTS(JROF,NFLEVG)*TSTEP
          PDE   (JROF)= PDIFTQ(JROF,NFLEVG)*TSTEP
          PDBLD (JROF)= PVDIS (JROF)       *TSTEP
          PDEWSS(JROF)= PSTRTU(JROF,NFLEVG)*TSTEP
          PDNSSS(JROF)= PSTRTV(JROF,NFLEVG)*TSTEP
          PDGWD (JROF)= PVDISG(JROF)       *TSTEP
          PDLGWS(JROF)= PUSTRG(JROF)       *TSTEP
          PDMGWS(JROF)= PVSTRG(JROF)       *TSTEP
          PDRO  (JROF)=(PRUISS(JROF) + PRUISP(JROF)      )*TSTEP
          PDSSR (JROF)= PFRSO (JROF,NFLEVG)*TSTEP
          PDSSRD(JROF)= PFRSOD(JROF)       *TSTEP
          PDSTR (JROF)= PFRTH (JROF,NFLEVG)*TSTEP
          PDSTRD(JROF)= PFRTHD(JROF)       *TSTEP
          PDTSR (JROF)= PFRSO (JROF,0     )*TSTEP
          PDTTR (JROF)= PFRTH (JROF,0     )*TSTEP
        ENDDO
      ELSE

        DO JROF=KIDIA,KFDIA
          PDCP  (JROF)=PDCP  (JROF)+
     &     (PFPLCL(JROF,NFLEVG)+PFPLCN(JROF,NFLEVG))*TSTEP
          PDLSP (JROF)=PDLSP (JROF)+
     &     (PFPLSL(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*TSTEP
          PDSF  (JROF)=PDSF  (JROF)+
     &     (PFPLCN(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*TSTEP
          PDCSF (JROF)=PDCSF (JROF)+ PFPLCN(JROF,NFLEVG)*TSTEP
          PDLSSF(JROF)=PDLSSF(JROF)+ PFPLSN(JROF,NFLEVG)*TSTEP
          PDSLHF(JROF)=PDSLHF(JROF)+(PFCLL (JROF)+PFCLN(JROF))*TSTEP
          PDSSHF(JROF)=PDSSHF(JROF)+ PDIFTS(JROF,NFLEVG)*TSTEP
          PDE   (JROF)=PDE   (JROF)+ PDIFTQ(JROF,NFLEVG)*TSTEP
          PDBLD (JROF)=PDBLD (JROF)+ PVDIS (JROF)       *TSTEP
          PDEWSS(JROF)=PDEWSS(JROF)+ PSTRTU(JROF,NFLEVG)*TSTEP
          PDNSSS(JROF)=PDNSSS(JROF)+ PSTRTV(JROF,NFLEVG)*TSTEP
          PDGWD (JROF)=PDGWD (JROF)+ PVDISG(JROF)       *TSTEP
          PDLGWS(JROF)=PDLGWS(JROF)+ PUSTRG(JROF)       *TSTEP
          PDMGWS(JROF)=PDMGWS(JROF)+ PVSTRG(JROF)       *TSTEP
          PDRO  (JROF)=PDRO  (JROF)+(PRUISS(JROF)
     &     + PRUISP(JROF)      )*TSTEP
          PDSSR (JROF)=PDSSR (JROF)+ PFRSO (JROF,NFLEVG)*TSTEP
          PDSSRD(JROF)=PDSSRD(JROF)+ PFRSOD(JROF)       *TSTEP
          PDSTR (JROF)=PDSTR (JROF)+ PFRTH (JROF,NFLEVG)*TSTEP
          PDSTRD(JROF)=PDSTRD(JROF)+ PFRTHD(JROF)       *TSTEP
          PDTSR (JROF)=PDTSR (JROF)+ PFRSO (JROF,0     )*TSTEP
          PDTTR (JROF)=PDTTR (JROF)+ PFRTH (JROF,0     )*TSTEP
        ENDDO

      ENDIF

!*       1.2  INSTANTANEOUS FIELDS

      LLMX2TPP=.FALSE.
      LLMN2TPP=.FALSE.
      IF(LDMLPP) THEN
        IMX2T = ISRCHEQ(NO2DGG,M2DGGP,1,201)
        IF(IMX2T.LE.NO2DGG) THEN
          LLMX2TPP=.TRUE.
        ENDIF   
        IMN2T = ISRCHEQ(NO2DGG,M2DGGP,1,202)
        IF(IMN2T.LE.NO2DGG) THEN
          LLMN2TPP=.TRUE.
        ENDIF  
      ENDIF

      DO JROF=KIDIA,KFDIA

        IF(LLMX2TPP.OR.LDFSTEP) THEN
          PDMX2T  (JROF) = PTCLS (JROF)
        ELSE
          PDMX2T  (JROF) = MAX(PTCLS (JROF),PDMX2T(JROF))
        ENDIF
        IF(LLMN2TPP.OR.LDFSTEP) THEN
          PDMN2T  (JROF) = PTCLS (JROF)
        ELSE
          PDMN2T  (JROF) = MIN(PTCLS (JROF),PDMN2T(JROF))
        ENDIF
        PDIE(JROF)    = PDIFTQ(JROF,NFLEVG) 
        PDISSHF(JROF) = PDIFTS(JROF,NFLEVG)
        PDIEWSS(JROF) = PSTRTU(JROF,NFLEVG) 
        PDINSSS(JROF) = PSTRTV(JROF,NFLEVG)

      ENDDO

!*       1.3  MEAN SEA LEVEL PRESSURE


      IF(LDMLPP) THEN
        DO JROF=KIDIA,KFDIA
          ZTB    (JROF) = PT   (JROF,NLEXTRAP)
          ZPRESBH(JROF) = PRESH(JROF,NFLEVG)
          ZPRESBF(JROF) = PRESF(JROF,NLEXTRAP)
        ENDDO
        CALL CTSTAR(KPROMA,KIDIA,KFDIA,ZTB,ZPRESBH,ZPRESBF,POROG,
     &   ZTSTAR,ZT0)
        CALL PPPMER(KPROMA,KIDIA,KFDIA,ZPRESBH,POROG,ZTSTAR,ZT0,
     &   PDMSL)
      ENDIF        

!*       1.4  TOTAL COLUMN WATER VAPOUR AND TOTAL COLUMN WATER

      IF(LDMLPP) THEN
        CALL GPPWC(KPROMA,KIDIA,KFDIA,NFLEVG,ZWCH,PQ,PRESH)
        DO JROF=KIDIA,KFDIA
          PDTCWV(JROF)=ZWCH(JROF,NFLEVG)
        ENDDO
        IF (LGPL.AND.LGPI) THEN
          DO JK=1,NFLEVG
            DO JROF=KIDIA,KFDIA
              ZWVLI(JROF,JK)=((PI(JROF,JK))+PL(JROF,JK))+PQ(JROF,JK)
            ENDDO
          ENDDO
          CALL GPPWC(KPROMA,KIDIA,KFDIA,NFLEVG,ZWCH,ZWVLI,PRESH)
        ENDIF   
        DO JROF=KIDIA,KFDIA
          PDTCW(JROF)=ZWCH(JROF,NFLEVG)
        ENDDO
      ENDIF        

!*       1.5  TOTAL COLUMN OZONE

      IF(LDMLPP.AND.LGPO3) THEN
        CALL GPTCO3(KPROMA,KIDIA,KFDIA,NFLEVG,PDELP,PO3,PDTCO3)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPEDIA
