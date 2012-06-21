SUBROUTINE SPCSIX(CDCONF,KM,KSTA,KEND,LDONEM,KSPEC2V,&
                 &PSPVORG,PSPDIVG,PSPTG,PSPSPG,&
                 &PSPVORGX,PSPDIVGX,PSPTGX,PSPSPGX)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,MYSETW   ,NPROCM   ,NPTRSV   ,NPTRSVF  ,NPSP
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : ROMEGA
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSIDG    ,&
            &LSITRIC  ,NSTART, LFULLIMP
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SCGMAP   ,SIRDEL   ,SIMO     ,SIMI     ,&
            &SIVP     ,SIHEG    ,SIHEG2   ,SITRICA  ,SITRICB  ,&
            &SITRICC  ,TDT      ,BETADT   ,VESL     ,&
            &XIDT     ,LIMPF,LVERFLT  ,REPSVFVO ,REPSVFDI ,&
            &NLEVVF
USE YOMLAP   , ONLY : NVALUE   ,NSE0     ,RLAPDI   ,RLAPIN
USE YOMGEM   , ONLY : RSTRET
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMMASS  , ONLY : XMSPT0   ,GMASSI   ,GMASS0   ,GMASS9   ,&
            &LMASCOR  ,LMASPRT
USE YOMFIMP  , ONLY : SPDIVO, SPDIVINC,SPDIVRH, SPDIVTD, BCOR

#ifdef DOC

!**** *SPCSIX* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS FOR LFULLIMP
                 SIMILAR TO SPCSI

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSIX(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KSTA    - First column processed
!                              KEND    - Last column processed
!                              LDONEM  - T if only one m if processed
!                              KSPEC2V - Wave space dimensioning 
!                              PSPVORG - Vorticity columns
!                              PSPDIVG - Divergence columns
!                              PSPTG   - Temperature columns
!                              PSPSPG  - Surface Pressure

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Cullen and Deborah Salmond

!     Modifications.
!        D.Salmond (15-10-01) FULLIMP mods
!     -------------
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSPEC2V



CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KM,KSTA,KEND
LOGICAL,INTENT(IN) :: LDONEM
REAL_B,INTENT(INOUT) :: PSPVORG(:,:)
REAL_B,INTENT(INOUT) :: PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG  (:,:)
REAL_B,INTENT(INOUT) :: PSPSPG (:)
REAL_B,INTENT(INOUT) :: PSPVORGX(:,:)
REAL_B,INTENT(INOUT) :: PSPDIVGX(:,:)
REAL_B,INTENT(INOUT) :: PSPTGX  (:,:)
REAL_B,INTENT(INOUT) :: PSPSPGX (:)

! === END OF INTERFACE BLOCK ===
REAL_B :: ZZSPVORG(NFLEVG,KSTA:KEND)
REAL_B :: ZZSPDIVG(NFLEVG,KSTA:KEND)
REAL_B :: ZZSPTG  (NFLEVG,KSTA:KEND)
REAL_B :: ZZSPSPG (       KSTA:KEND)

REAL_B :: ZSDIV  (NFLEVG,KSTA:KEND)
REAL_B :: ZHELP  (NFLEVG,KSTA:KEND)
REAL_B :: ZST    (NFLEVG,KSTA:KEND)
REAL_B :: ZSP    (       KSTA:KEND)
REAL_B :: ZSDIVP (NFLEVG,KSTA:KEND)
REAL_B :: ZSPDIVP(NFLEVG,KSTA:KEND)

REAL_B :: ZSDIVPL (NFLEVG,KM:NSMAX,2)
REAL_B :: ZSPDIVPL(NFLEVG,KM:NSMAX,2)

REAL_B :: ZALPHA (KM:NSMAX+1)
REAL_B :: ZDENIM (KM:NSMAX+1)
REAL_B :: ZEPSI  (KM:NSMAX)
REAL_B :: ZFPLUS (KM:NSMAX+1)
REAL_B :: ZFMINUS(KM:NSMAX+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, ILO, IMSP, IN, IOFF, IRSP, IS0, IS02,&
             &ISE, ISPCOL, ISTART, JL, JLEV, JN, JSP

!     LOCAL REAL SCALARS
REAL_B :: ZAL, ZBDT, ZBDT2, ZEM, ZEN, ZF, ZLNRAT, ZTEMP
REAL_B :: BC1, BC2


IF(.NOT.LFULLIMP)CALL ABOR1('SPCSIX: SHOULD NOT BE CALLED IF .NOT.LFULLIMP')

! Note allowance for stretched grid not in this version

! The use of nvalue must match the definition in sulap.F

! ---------------------------------------------------------------


IF(NCONF == 1 &
   &.OR.NCONF == 131 &
   &.OR.NCONF == 401 &
   &.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)THEN

  IF (LDONEM) THEN
    IOFF=NPTRSVF(MYSETV)-1
  ELSE
    IOFF=NPTRSV(MYSETV)-1
  ENDIF
  ISPCOL=KEND-KSTA+1

!       To avoid interface blocks we copy data to local arrays

  ZZSPVORG(1:NFLEVG,KSTA:KEND)=PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (         KSTA:KEND)=PSPSPG (         KSTA:KEND)

  IF (CDCONF == 'A'.OR.CDCONF == 'I'.OR.CDCONF == 'T') THEN

!*       0.5   GLOBAL MASS CORRECTION.
!              -----------------------

    IF(LMASCOR) THEN
!           do mass correction for shared memory when KM=0 or
!                              for distributed memory on appropriate processor
      IF((LDONEM.AND.KM == 0.AND.NPSP == 1).OR.&
       &(.NOT.LDONEM.AND.MYSETW == NPROCM(0).AND.NPSP == 1)) THEN
!       ln(ps) : copy from XMSPT0=grid point average
        GMASS0=XMSPT0

        IF (NSTEP == NSTART) THEN
!                 preserve mass at start of run.
          GMASSI=GMASS0
          GMASS9=GMASS0
        ELSEIF (GMASSI == _ZERO_) THEN
!                 no mass information saved across last restart.
!                 set 'initial' mass to current restart value.
          GMASSI=GMASS0
          GMASS9=GMASS0
        ENDIF

        IF (LMASPRT) THEN
          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) '*** SPC at step ',NSTEP,' *** START ***'
          WRITE(NULOUT,*) '   Initial mass = ',GMASSI
          WRITE(NULOUT,*) '   Timelag mass = ',GMASS9
          WRITE(NULOUT,*) '   Current mass = ',GMASS0
          WRITE(NULOUT,*) '   Uncorrected value:'
          WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',PSPSPG(1)
          WRITE(NULOUT,*) '   Equiv.  mass = ',EXP(PSPSPG(1))
          WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',&
           &'PSPSPG(KSTA) :', PSPSPG(KSTA),&
           &'   KSTA : ',KSTA
          WRITE(NULOUT,*) '   Equiv.  mass = ',&
           &'EXP(PSPSPG(KSTA))',EXP(PSPSPG(KSTA))
        ENDIF

        IF (LMASCOR) THEN
!                compute and apply mass correction.

          ZLNRAT=LOG(GMASS9/GMASSI)
          ZZSPSPG(KSTA)=PSPSPG(KSTA)-ZLNRAT

          IF (LMASPRT) THEN
            WRITE(NULOUT,*) '   Corrected value:'
            WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',ZZSPSPG(1)
            WRITE(NULOUT,*) '   Equiv.  mass = ',EXP(ZZSPSPG(1))
            WRITE(NULOUT,*) '   ln(ps) (m=0,n=0) = ',&
             &' ZZSPSPG(KSTA) : ', ZZSPSPG(KSTA),&
             &'   KSTA : ',KSTA
            WRITE(NULOUT,*) '   Equiv.  mass = ',&
             &' EXP(ZZSPSPG(KSTA)) : ',EXP(ZZSPSPG(KSTA))
          ENDIF

        ENDIF

        IF (LMASPRT) THEN
          WRITE(NULOUT,*)'*** SPC at step ',NSTEP,' ***  END  ***'
        ENDIF

!              update time-lagged mass.
        GMASS9=GMASS0

      ENDIF
    ENDIF

!*       1.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        1.1  Preliminary initialisations.

    ZBDT=BCOR*TDT
    ZBDT2=ZBDT**2

!            Set up helper arrays for implicit Coriolis case

    ZEM=REAL(KM)
    ZAL=2.0*ZBDT*ROMEGA*ZEM
    ILO=KM
    IF (KM.EQ.0) THEN
      ZALPHA(0)=0.0
      ZDENIM(0)=0.0
      ZEPSI(0)=0.0
      ILO=1
    ENDIF
    DO JL=ILO,NSMAX
      ZEN=REAL(JL)
      ZALPHA(JL)=ZAL/(ZEN*(ZEN+1.0))
      ZDENIM(JL)=1.0/(1.0+ZALPHA(JL)**2)
      ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0*ZEN*ZEN-1.0))
    ENDDO
    ZALPHA(NSMAX+1)=0.0
    ZDENIM(NSMAX+1)=0.0

    IF (KM.EQ.0) THEN
      ZFPLUS(0)=0.0
      ZFMINUS(0)=0.0
    ENDIF
    ZF=2.0*ZBDT*ROMEGA
    DO JL=ILO,NSMAX-1
      ZEN=REAL(JL)
      ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0)
      ZFMINUS(JL)=ZF*(ZEN+1.0)*ZEPSI(JL)/ZEN
    ENDDO
    ZEN=REAL(NSMAX)
    ZFPLUS(NSMAX)=0.0
    ZFMINUS(NSMAX)=ZF*(ZEN+1.0)*ZEPSI(NSMAX)/ZEN
    ZFPLUS(NSMAX+1)=0.0
    ZFMINUS(NSMAX+1)=0.0


 
!*        1.2  Computes right-hand side of Helmholtz equation.



!      Compute tendencies from prognostic variables
 

    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)-PSPTGX(JLEV,JSP)
        ZZSPVORG(JLEV,JSP)=ZZSPVORG(JLEV,JSP)-PSPVORGX(JLEV,JSP)
        ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)- &
         PSPDIVGX(JLEV,JSP)
      ENDDO
    ENDDO

    DO JSP=KSTA,KEND
      ZZSPSPG(JSP)=ZZSPSPG(JSP)-PSPSPGX(JSP)
    ENDDO

 

!*        1.2  Computes right-hand side of Helmholtz equation.

    CALL SIGAM(1,NFLEVG,ZSDIV,ZZSPTG,ZZSPSPG,ISPCOL)
    
    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
          ZSDIV(JLEV,JSP)=ZZSPDIVG(JLEV,JSP) &
     &               -ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO
         

!        For implicit Coriolis case, multiply rhs of vorticity equn by INV[J]
!        Careful : LIMPF assumes all n-values are available !


    IF (KM.GT.0) THEN
      DO JLEV=1,NFLEVG
        DO JN=KM,NSMAX
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZTEMP=ZDENIM(JN)*(ZZSPVORG(JLEV,IMSP) &
     &                     +ZALPHA(JN)*ZZSPVORG(JLEV,IRSP))
          ZZSPVORG(JLEV,IRSP)=ZDENIM(JN)*(ZZSPVORG(JLEV,IRSP) &
     &                     -ZALPHA(JN)*ZZSPVORG(JLEV,IMSP))
          ZZSPVORG(JLEV,IMSP)=ZTEMP
        ENDDO
      ENDDO
    ENDIF

!        Add [F] * result to rhs of Helmholtz equation

    DO JLEV=1,NFLEVG
      DO JN=KM+1,NSMAX
        IRSP=KSTA+(JN-KM)*2
        IMSP=IRSP+1
        ZSDIV(JLEV,IRSP)=ZSDIV(JLEV,IRSP) &
     &                     + ZFMINUS(JN)*ZZSPVORG(JLEV,IRSP-2)
        ZSDIV(JLEV,IMSP)=ZSDIV(JLEV,IMSP) &
     &                     + ZFMINUS(JN)*ZZSPVORG(JLEV,IMSP-2)
      ENDDO
    ENDDO

    DO JLEV=1,NFLEVG
      DO JN=KM,NSMAX-1
        IRSP=KSTA+(JN-KM)*2
        IMSP=IRSP+1
        ZSDIV(JLEV,IRSP)=ZSDIV(JLEV,IRSP) &
     &                     + ZFPLUS(JN)*ZZSPVORG(JLEV,IRSP+2)
        ZSDIV(JLEV,IMSP)=ZSDIV(JLEV,IMSP) &
     &                     + ZFPLUS(JN)*ZZSPVORG(JLEV,IMSP+2)
      ENDDO
    ENDDO

! Restore full value of fields
    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        ZZSPVORG(JLEV,JSP)=ZZSPVORG(JLEV,JSP)+ &
     &            PSPVORGX(JLEV,JSP)
        ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)+PSPTGX(JLEV,JSP)
      ENDDO
    ENDDO
           
    DO JSP=KSTA,KEND
      ZZSPSPG(JSP)=ZZSPSPG(JSP)+PSPSPGX(JSP)
    ENDDO


!*        1.3  Solve Helmholtz equation



!           Current space --> vertical eigenmodes space.

    CALL MXMAOP(SIMI,1,NFLEVG,ZSDIV,1,NFLEVG,ZSDIVP,1,NFLEVG, &
     &                  NFLEVG,NFLEVG,ISPCOL)


!               Solve complex pentadiagonal system for model integration

    CALL SIMPLICO(KM,NSMAX,NFLEVG,NFLEVG,ZALPHA(KM), &
     &           ZDENIM(KM),ZFPLUS(KM),ZFMINUS(KM),SIVP,RLAPDI(0), &
     &           ZBDT2,ZSDIVP,ZSPDIVP)


!           Vertical eigenmodes space --> current space.



    CALL MXMAOP(SIMO,1,NFLEVG,ZSPDIVP,1,NFLEVG,ZSDIV,1, &
     &                  NFLEVG,NFLEVG,NFLEVG,ISPCOL)



! Update divergence and store divergence tendency and residual
    IF (CDCONF.NE.'T') THEN

      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          SPDIVRH(JLEV,JSP)=ZSDIV(JLEV,JSP)- &
     &            ZZSPDIVG(JLEV,JSP)
          IF (NSTEP.GT.0) &
     &           SPDIVINC(JLEV,JSP)=ZSDIV(JLEV,JSP)- &
     &           SPDIVTD(JLEV,JSP)
          SPDIVTD(JLEV,JSP)=ZSDIV(JLEV,JSP)
          SPDIVO(JLEV,JSP)=PSPDIVGX(JLEV,JSP)
          ZZSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)+ &
     &            PSPDIVGX(JLEV,JSP)
          PSPDIVGX(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)
        ENDDO
      ENDDO
           

    ELSE ! If CDCONF=T



      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
! Correction to dD/Dt at time t+dt
          ZHELP(JLEV,JSP)=SPDIVTD(JLEV,JSP)
          SPDIVTD(JLEV,JSP)= &
     &           ZSDIV(JLEV,JSP)+PSPDIVGX(JLEV,JSP) &
     &           -SPDIVO(JLEV,JSP)
          SPDIVINC(JLEV,JSP)=SPDIVINC(JLEV,JSP) &
     &           +SPDIVTD(JLEV,JSP)-ZHELP(JLEV,JSP)
! Accumulate second derivative of D for diagnostics
          IF (NSTEP.EQ.0)  &
     &            SPDIVINC(JLEV,JSP)=SPDIVTD(JLEV,JSP)
          SPDIVRH(JLEV,JSP)=ZSDIV(JLEV,JSP)- &
     &           ZZSPDIVG(JLEV,JSP)
!   Correct  D(t+dt)
          ZZSPDIVG(JLEV,JSP)=PSPDIVGX(JLEV,JSP) &
     &            +ZSDIV(JLEV,JSP)
          PSPDIVGX(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)

        ENDDO
      ENDDO

    ENDIF

!*       1.4  Increment temperature and surface pressure


    CALL SITNU(1,NFLEVG,ZSDIV,ZST,ZSP,ISPCOL)
    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
        PSPTGX(JLEV,JSP)=ZZSPTG(JLEV,JSP)
      ENDDO
    ENDDO

    DO JSP=KSTA,KEND
      ZZSPSPG(JSP)=ZZSPSPG(JSP)-ZBDT*ZSP(JSP)
      PSPSPGX(JSP)=ZZSPSPG(JSP)
    ENDDO
              



!*       1.5  Increment vorticity

    DO JLEV=1,NFLEVG
      IF (KM.EQ.0) THEN
        DO JN=2,NSMAX
          IRSP=KSTA+(JN-KM)*2
          ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP) &
   &               -ZDENIM(JN)*ZFMINUS(JN)*ZSDIV(JLEV,IRSP-2)
        ENDDO
        DO JN=1,NSMAX-1
          IRSP=KSTA+(JN-KM)*2
          ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP) &
   &               -ZDENIM(JN)*ZFPLUS(JN)*ZSDIV(JLEV,IRSP+2)
        ENDDO
      ELSE
        DO JN=KM+1,NSMAX
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP) &
   &               -ZDENIM(JN)*ZFMINUS(JN)*(ZSDIV(JLEV,IRSP-2) &
   &                   -ZALPHA(JN)*ZSDIV(JLEV,IMSP-2))
          ZZSPVORG(JLEV,IMSP)=ZZSPVORG(JLEV,IMSP) &
   &               -ZDENIM(JN)*ZFMINUS(JN)*(ZSDIV(JLEV,IMSP-2) &
   &                   +ZALPHA(JN)*ZSDIV(JLEV,IRSP-2))
        ENDDO
        DO JN=KM,NSMAX-1
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP) &
   &               -ZDENIM(JN)*ZFPLUS(JN)*(ZSDIV(JLEV,IRSP+2) &
   &                   -ZALPHA(JN)*ZSDIV(JLEV,IMSP+2))
          ZZSPVORG(JLEV,IMSP)=ZZSPVORG(JLEV,IMSP) &
   &               -ZDENIM(JN)*ZFPLUS(JN)*(ZSDIV(JLEV,IMSP+2) &
   &                   +ZALPHA(JN)*ZSDIV(JLEV,IRSP+2))
        ENDDO
      ENDIF
    ENDDO


  ENDIF


  PSPVORG(1:NFLEVG,KSTA:KEND)=ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPVORGX(1:NFLEVG,KSTA:KEND)=ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (         KSTA:KEND)=ZZSPSPG (         KSTA:KEND)


!*       1.6  VERTICAL FILTER
! 2-del-eta filter:  eps*f_(i-1) +(1-2*eps)*f_i + eps*f_(i+1)
! on VOR and DIV for levs 1 to NLEVVF


  IF (LVERFLT.AND.(CDCONF == 'A'.OR.CDCONF.EQ.'T')) THEN

    PSPVORG(1,KSTA:KEND)=  ZZSPVORG(1,KSTA:KEND)&
               &+REPSVFVO*(ZZSPVORG(2,KSTA:KEND)-ZZSPVORG(1,KSTA:KEND))
    PSPDIVG(1,KSTA:KEND)=  ZZSPDIVG(1,KSTA:KEND)&
               &+REPSVFDI*(ZZSPDIVG(2,KSTA:KEND)-ZZSPDIVG(1,KSTA:KEND))
    DO JLEV=2,NLEVVF
      PSPVORG(JLEV,KSTA:KEND)=  ZZSPVORG(JLEV,KSTA:KEND)&
                                &+ REPSVFVO*(ZZSPVORG(JLEV-1,KSTA:KEND)&
                                &-_TWO_*ZZSPVORG(JLEV,KSTA:KEND)&
                                &+ ZZSPVORG(JLEV+1,KSTA:KEND))
      PSPDIVG(JLEV,KSTA:KEND)=  ZZSPDIVG(JLEV,KSTA:KEND)&
                                &+ REPSVFDI*(ZZSPDIVG(JLEV-1,KSTA:KEND)&
                                &-_TWO_*ZZSPDIVG(JLEV,KSTA:KEND)&
                                &+ ZZSPDIVG(JLEV+1,KSTA:KEND))
    ENDDO
  ENDIF

ENDIF

!   If Correction step, just reset extra fields as copy of end timestep values
PSPVORGX (1:NFLEVG,KSTA:KEND) = PSPVORG(1:NFLEVG,KSTA:KEND)
PSPTGX   (1:NFLEVG,KSTA:KEND) = PSPTG  (1:NFLEVG,KSTA:KEND)
PSPDIVGX (1:NFLEVG,KSTA:KEND) = PSPDIVG(1:NFLEVG,KSTA:KEND)
PSPSPGX  (         KSTA:KEND) = PSPSPG (         KSTA:KEND)

RETURN

END SUBROUTINE SPCSIX
