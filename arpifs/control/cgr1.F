      SUBROUTINE CGR1

!**** *CGR1*  - Controls the sensitivity job at level 1.

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Sensitivity to boundary conditions (orography)

!**   Interface.
!     ----------
!        *CALL* *CGR1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------     SU1YOM - initialize level 1 commons
!                    SIM4D  - Computes gradient
!                    SCAAS  - Scalar product
!                    GRTEST - Test of the gradient
!                    M1QN3  - Minimisation routine

!     Reference.
!     ----------
!        ...

!     Author.
!     -------
!        Laurent LABBE *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 93-01-25 (from routine CVA1)
!        Modified : 93-12-10 by Florence RABIER (post-processing active in 801)
!        Modified : 94-03-09 by Laurent Labbe (minimisation for 821)
!        Modified : 94-09-12 by Florence RABIER (compute step size for 801)
!        Modified : 94-09-20 by Mike Fisher (determine convergence using RCVGE)
!        Modified : 96-01-16 by F. Bouttier (rm VATRA, update GRTEST)
!        Modified : 96-09-25 by F. Rabier (compute trajectory full physics 
!                                         if LTRAJ=F and L801TL=T)
!        Modified : 97-07-18 by G. Hello (compute trajectory full physics
!                                         for MF
!     --------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFGPUA   ,LGPL     ,LGPI     ,LGPA
      USE YOMCT0   , ONLY : NCONF    ,LTRAJ    ,LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVAR   , ONLY : NITER    ,NSIMU    ,NINFRA   ,NMIMP    ,
     &            NSIM4D   ,NSIM4DL  ,RDX      ,RXMIN    ,RCVGE    ,
     &            LTEST    ,LTWANA
      USE YOMSENS  , ONLY : LSTEP    ,LMINI
      USE YOMVRTL  , ONLY : L801TL
      USE YOMIOMI  , ONLY : NMUPD    ,NMTRA    ,LINMEM   ,LWARM
      USE YOEPHY   , ONLY : LEPHYS   ,LEAERO   ,LECOND   ,LECUMF   ,
     &            LEDCLD   ,LEEVAP   ,LEGWDG   ,LEOZOC   ,LEQNGT   ,
     &            LERADC   ,LERADI   ,LERADS   ,LESATU   ,LESICE   ,
     &            LESURF   ,LEVDIF   ,LEDYNT   ,LEZERO   ,LAGPHY   ,
     &            LEPCLD   ,LEO3CH
      USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LCVRA    ,LGWD     ,
     &            LHMTO    ,LNEBCO   ,LNEBN    ,LNEBT    ,LRAY     ,
     &            LSFHYD   ,LSTRA    ,LTHERMO  ,LVDIF
      USE YOMDYN   , ONLY : LFREIN

      IMPLICIT LOGICAL(L)


      INTEGER ITBMIN(5)
      DIMENSION ZVAZX2(NVADIM),ZVAZG2(NVADIM),ZD(NVADIM)
      REAL ZCOST2,ZSTEP,ZTRIAL
      REAL ZVATRA(8*NVADIM)
      EXTERNAL SCAAS,SIM4D,CTONB,CTCAB
!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1 and control variable
!              --------------------------------------

      CALL SU1YOM
      IF (NCONF.NE.801) THEN
        N1POS=0
      ENDIF
      N1GDI=0
      N1SDI=1
!      ------------------------------------------------------------------

!*       2.    Call level 2 control routine.
!              -----------------------------


!*       2.1  Trajectory computation if L801TL
!             --------------------------------
      IF(.NOT.LTRAJ.AND.L801TL) THEN
        CALL CNT2
        IF (LECMWF) THEN
          LEPHYS=.FALSE.
          LEVDIF=.FALSE.
          LESURF=.FALSE.
          LECOND=.FALSE.
          LECUMF=.FALSE.
          LEEVAP=.FALSE.
          LEGWDG=.FALSE.
          LEOZOC=.FALSE.
          LEQNGT=.FALSE.
          LERADC=.FALSE.
          LERADI=.FALSE.
          LERADS=.FALSE.
          LESICE=.FALSE.
          LEAERO=.FALSE.
          LEDCLD=.FALSE.
          LEDYNT=.FALSE.
          LEZERO=.FALSE.
          LESATU=.FALSE.
          LAGPHY=.FALSE.
          LEO3CH=.FALSE.
          LEPCLD=.FALSE.
          LGPL=.FALSE.
          LGPI=.FALSE.
          LGPA=.FALSE.
          NFGPUA=0
        ELSE
          LMPHYS=.FALSE.
          LTHERMO=.FALSE.
          LVDIF=.FALSE.
          LRAY=.FALSE.
          LGWD=.FALSE.
          LCVRA=.FALSE.
          LSTRA=.FALSE.
          LSFHYD=.FALSE.
          LNEBT=.FALSE.
          LNEBCO=.FALSE.
          LNEBN=.FALSE.
          LNEIGE=.FALSE.
          LHMTO=.FALSE.
          LFREIN=.FALSE.
        ENDIF
      ENDIF

!*       2.2  First call to simulator
!             -----------------------
!!
      IF (LELAM) THEN
        CALL SUALLT
        CALL SUELLT
      ENDIF
!!
      ZF=0.
      INDIC=4
      CALL SIM4D(INDIC,NVADIM,VAZX,ZF,VAZG,0)
      ZFI=ZF

      ZGI=0.
      CALL SCAAS(NVADIM,VAZG,VAZG,ZGI)
      WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED :''
     &     ,E13.7,''COST FUNCTION : '',E13.7)')
     &     ZGI,ZF
!      ------------------------------------------------------------------

!*       3.    Test of the gradient.
!              ---------------------

      IF(LTEST)THEN
        CALL GRTEST(SIM4D,SCAAS,NVADIM,VAZX,ZF,VAZG,RDX,15)
      ENDIF
!      -----------------------------------------------------------------

!*       4.   Cost function minimisation
!             --------------------------

      IF(LMINI.AND..NOT.L801TL)THEN

!*       4.1  Various initializations
!             -----------------------
        DO I=1,5
          ITBMIN(I)=0
        ENDDO
        IDPROB=NVADIM
        ZDX=RXMIN
        ZDF1=ZF/NINFRA
        ZEPS=RCVGE
        IMP=NMIMP
        IO=NULOUT
        INFO=0
        ITER=NITER
        ISIM=NSIMU

!*       4.2  Quasi Newton minimisation
!             -------------------------
        CALL SUHESS(NMUPD,NVADIM,NMTRA,ZVATRA,LINMEM,LWARM)
        CALL M1QN3(SIM4D,SCAAS,CTONB,CTCAB,IDPROB,VAZX,ZF,VAZG,ZDX,
     &   ZDF1,ZEPS,IMP,IO,INFO,ITER,ISIM,ITBMIN,ZVATRA,
     &   NMTRA)

!*       4.3  Writes the optimized orography on file
!             --------------------------------------

        CALL CAIN(NVADIM,VAZX)

        NSIM4D=NSIM4DL
        LTWANA=.TRUE.
        CALL STEPO('A00000000')
        LTWANA=.FALSE.

!*       4.4  Test of the quality of the gradient
!             -----------------------------------
        ZF=0.
        INDIC=4
        CALL SIM4D(INDIC,NVADIM,VAZX,ZF,VAZG,NSIM4D)

        ZGF=0.
        CALL SCAAS(NVADIM,VAZG,VAZG,ZGF)
        WRITE(UNIT=NULOUT,FMT='('' FINAL GRADIENT NORM SQUARED :''
     &   ,E13.7,''COST FUNCTION : '',E13.7)')
     &   ZGF,ZF
        WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL GRADIENT :''
     &   ,E13.7,''COST FUNCTION : '',E13.7)')
     &   ZGF/ZGI,ZF/ZFI

      ENDIF


!      -----------------------------------------------------------------

!*       5.   Cost function minimisation in the case 801
!             ------------------------------------------

      IF(L801TL.AND.(LSTEP.OR.LMINI))THEN

!*       5.1  Various initializations
!             -----------------------
        DO I=1,5
          ITBMIN(I)=0
        ENDDO
        IDPROB=NVADIM
        ZDX=RXMIN
        ZDF1=ZF/NINFRA
        ZEPS=RCVGE
        IMP=NMIMP
        IMP=10
        IO=NULOUT
        INFO=0
        ITER=NITER
        ISIM=NSIMU

!*       5.2  Quasi Newton minimisation
!             -------------------------
        IF (LMINI) THEN
          CALL SUHESS(NMUPD,NVADIM,NMTRA,ZVATRA,LINMEM,LWARM)
          CALL M1QN3(SIM4D,SCAAS,CTONB,CTCAB,IDPROB,VAZX,ZF,VAZG,ZDX,
     &     ZDF1,ZEPS,IMP,IO,INFO,ITER,ISIM,ITBMIN,ZVATRA,
     &     NMTRA)


        ELSE

!*       5.3  Compute step-size
!             -----------------
!           ZD= DESCENT DIRECTION
          DO I=1,NVADIM
            ZD(I)=-VAZG(I)
          ENDDO
          ZGI=0.
          CALL SCAAS(NVADIM,ZD,ZD,ZGI)
          WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED :''
     &     ,E13.7)') ZGI
          ZTRIAL=1./SQRT(ZGI)
!           TRIAL POINT
          DO I=1,NVADIM
            ZVAZX2(I)=VAZX(I)+ZTRIAL*ZD(I)
          ENDDO
          INDIC=4
          ZCOST2=0.
          CALL SIM4D(INDIC,NVADIM,ZVAZX2,ZCOST2,ZVAZG2,0)
          ZGN=0.
          CALL SCAAS(NVADIM,ZVAZG2,ZVAZG2,ZGN)
          WRITE(UNIT=NULOUT
     &     ,FMT='('' AT TRIAL POINT  GRADIENT NORM SQUARED :''
     &     ,E13.7,''COST FUNCTION : '',E13.7)')
     &     ZGN,ZCOST2
!           CALCULATE OPTIMAL STEP LENGTH
          ZGN=0.
          CALL SCAAS(NVADIM,VAZG,ZD,ZGN)
          ZG2=0.
          CALL SCAAS(NVADIM,ZVAZG2,ZD,ZG2)
          ZSTEP=ZGN*ZTRIAL/(ZGN-ZG2)
          WRITE(UNIT=NULOUT,FMT='('' STEP SIZE :''
     &     ,E13.7)') ZSTEP
!           EVALUATION OF THE COST AND GRADIENT AT NEW POINT
          DO I=1,NVADIM
            ZVAZX2(I)=VAZX(I)+ZSTEP*ZD(I)
          ENDDO
          INDIC=4
          ZCOST2=0.
          CALL SIM4D(INDIC,NVADIM,ZVAZX2,ZCOST2,ZVAZG2,0)
          ZGN=0.
          CALL SCAAS(NVADIM,ZVAZG2,ZVAZG2,ZGN)
          WRITE(UNIT=NULOUT
     &     ,FMT='('' AT NEW POINT  GRADIENT NORM SQUARED :''
     &     ,E13.7,''COST FUNCTION : '',E13.7)')
     &     ZGN,ZCOST2
        ENDIF
      ENDIF

!      ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CGR1
