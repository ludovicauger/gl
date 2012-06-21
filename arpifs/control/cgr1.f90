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
!        Modified : 98-01-06 by F. Rabier (Update for new suhess)
!        Modified : 98-01-10 by M.Hamrud (Minimisation parallelized)
!     --------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFGPUA   ,LGPL     ,LGPI     ,LGPA
      USE YOMCT0   , ONLY : NCONF    ,LTRAJ    ,LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVAR   , ONLY : NITER    ,NSIMU    ,NINFRA   ,NMIMP    ,
     &            NSIM4D   ,NSIM4DL  ,RDX      ,RXMIN    ,RCVGE    ,
     &            LTEST    ,LTWANA   ,LWREINI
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
      USE YOMCAIN  , ONLY : CAIN
      USE YOM_DISTRIBUTED_VECTORS
      USE SUB_SCAAS

      IMPLICIT LOGICAL(L)


      INTEGER ITBMIN(5)
      TYPE (DISTRIBUTED_VECTOR) ZVAZX2,ZVAZG2,ZD
      TYPE (DISTRIBUTED_VECTOR) :: ZYBAR(NMUPD),ZSBAR(NMUPD)
      TYPE (DISTRIBUTED_VECTOR) :: ZDIAG
      REAL ZCOST2,ZSTEP,ZTRIAL
      EXTERNAL SIM4D,CTONB,CTCAB
!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1 and control variable
!              --------------------------------------

      CALL ALLOCATE_VECTOR(ZVAZX2,NVADIM)
      CALL ALLOCATE_VECTOR(ZVAZG2,NVADIM)
      CALL ALLOCATE_VECTOR(ZD,NVADIM)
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
        CALL SUALLT7
        IF (LELAM) CALL SUELLT7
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
     &     ,E14.7,''COST FUNCTION : '',E14.7)')
     &     ZGI,ZF
!      ------------------------------------------------------------------

!*       3.    Test of the gradient.
!              ---------------------
      IF(LTEST)THEN
        CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,15,NULOUT)
      ELSEIF(LELAM .AND. LWREINI) THEN

!        3.1   Write perturbed initial file for Aladin 
!              --------------------------------------
        CALL EWREINI(SIM4D,NVADIM,VAZX,VAZG,RDX)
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
        CALL ALLOCATE_VECTOR(ZDIAG,NVADIM)
        IF (LINMEM) THEN
          INMUPD=NMUPD
        ELSE
          INMUPD=1
        ENDIF
        DO JUPD=1,INMUPD
          CALL ALLOCATE_VECTOR(ZYBAR(JUPD),NVADIM)
          CALL ALLOCATE_VECTOR(ZSBAR(JUPD),NVADIM)
        ENDDO

!*       4.2  Quasi Newton minimisation
!             -------------------------
        CALL SUHESS(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,LINMEM,LWARM)
        CALL M1QN3(SIM4D,SCAAS_DV_DV,CTONB,CTCAB,IDPROB,VAZX,ZF,VAZG,ZDX
     &   ,ZDF1,ZEPS,IMP,IO,INFO
     &   ,ITER,ISIM,ITBMIN,NMUPD,INMUPD,ZDIAG,ZYBAR,ZSBAR)

        WRITE(NULOUT,*) 'Output mode of m1qn3=',INFO,' which means :'
        IF(INFO<0)  WRITE(NULOUT,*) ' simulator returned indic<0'
        IF(INFO==0) WRITE(NULOUT,*) ' simulator returned indic=0'
        IF(INFO==1) WRITE(NULOUT,*) ' gradient test is satisfied'
        IF(INFO==2) WRITE(NULOUT,*) ' error in m1qn3 input arguments'
        IF(INFO==3) WRITE(NULOUT,*) ' line-search blocked on tmax'
        IF(INFO==4) WRITE(NULOUT,*) ' max number of iterations reached'
        IF(INFO==5) WRITE(NULOUT,*) ' max number of simulations reached'
        IF(INFO==6) WRITE(NULOUT,*) ' line-search blocked on dxmin'
        IF(INFO==7) WRITE(NULOUT,*) ' bad gradient, line-search failed'
        IF(INFO>7)  WRITE(NULOUT,*) '   (unknown output mode ???)'

!*       4.3  Writes the optimized orography on file
!             --------------------------------------

        CALL CAIN(VAZX)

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
     &   ,E14.7,''COST FUNCTION : '',E14.7)')
     &   ZGF,ZF
        WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL GRADIENT :''
     &   ,E14.7,''COST FUNCTION : '',E14.7)')
     &   ZGF/ZGI,ZF/ZFI

        CALL DEALLOCATE_VECTOR(ZDIAG)
        DO JUPD=1,INMUPD
          CALL DEALLOCATE_VECTOR(ZYBAR(JUPD))
          CALL DEALLOCATE_VECTOR(ZSBAR(JUPD))
        ENDDO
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
        CALL ALLOCATE_VECTOR(ZDIAG,NVADIM)
        IF (LINMEM) THEN
          INMUPD=NMUPD
        ELSE
          INMUPD=1
        ENDIF
        DO JUPD=1,INMUPD
          CALL ALLOCATE_VECTOR(ZYBAR(JUPD),NVADIM)
          CALL ALLOCATE_VECTOR(ZSBAR(JUPD),NVADIM)
        ENDDO

!*       5.2  Quasi Newton minimisation
!             -------------------------
        IF (LMINI) THEN
          CALL SUHESS(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,
     &     LINMEM,LWARM)
          CALL M1QN3(SIM4D,SCAAS_DV_DV,CTONB,CTCAB,IDPROB
     &     ,VAZX,ZF,VAZG,ZDX
     &     ,ZDF1,ZEPS,IMP,IO,INFO
     &     ,ITER,ISIM,ITBMIN,NMUPD,INMUPD,ZDIAG,ZYBAR,ZSBAR)

          CALL DEALLOCATE_VECTOR(ZDIAG)
          DO JUPD=1,INMUPD
            CALL DEALLOCATE_VECTOR(ZYBAR(JUPD))
            CALL DEALLOCATE_VECTOR(ZSBAR(JUPD))
          ENDDO

        ELSE

!*       5.3  Compute step-size
!             -----------------
!           ZD= DESCENT DIRECTION
          ZD%LOCAL(:)=-VAZG%LOCAL(:)
          ZGI=0.
          CALL SCAAS(NVADIM,ZD,ZD,ZGI)
          WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED :''
     &     ,E14.7)') ZGI
          ZTRIAL=1./SQRT(ZGI)
!           TRIAL POINT
          ZVAZX2%LOCAL(:)=VAZX%LOCAL(:)+ZTRIAL*ZD%LOCAL(:)
          INDIC=4
          ZCOST2=0.
          CALL SIM4D(INDIC,NVADIM,ZVAZX2,ZCOST2,ZVAZG2,0)
          ZGN=0.
          CALL SCAAS(NVADIM,ZVAZG2,ZVAZG2,ZGN)
          WRITE(UNIT=NULOUT
     &     ,FMT='('' AT TRIAL POINT  GRADIENT NORM SQUARED :''
     &     ,E14.7,''COST FUNCTION : '',E14.7)')
     &     ZGN,ZCOST2
!           CALCULATE OPTIMAL STEP LENGTH
          ZGN=0.
          CALL SCAAS(NVADIM,VAZG,ZD,ZGN)
          ZG2=0.
          CALL SCAAS(NVADIM,ZVAZG2,ZD,ZG2)
          ZSTEP=ZGN*ZTRIAL/(ZGN-ZG2)
          WRITE(UNIT=NULOUT,FMT='('' STEP SIZE :''
     &     ,E14.7)') ZSTEP
!           EVALUATION OF THE COST AND GRADIENT AT NEW POINT
          ZVAZX2%LOCAL(:)=VAZX%LOCAL(:)+ZSTEP*ZD%LOCAL(:)
          INDIC=4
          ZCOST2=0.
          CALL SIM4D(INDIC,NVADIM,ZVAZX2,ZCOST2,ZVAZG2,0)
          ZGN=0.
          CALL SCAAS(NVADIM,ZVAZG2,ZVAZG2,ZGN)
          WRITE(UNIT=NULOUT
     &     ,FMT='('' AT NEW POINT  GRADIENT NORM SQUARED :''
     &     ,E14.7,''COST FUNCTION : '',E14.7)')
     &     ZGN,ZCOST2
        ENDIF
      ENDIF

      CALL DEALLOCATE_VECTOR(ZVAZX2)
      CALL DEALLOCATE_VECTOR(ZVAZG2)
      CALL DEALLOCATE_VECTOR(ZD)
!      ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CGR1
