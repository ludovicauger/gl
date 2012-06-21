SUBROUTINE SPCSI(CDCONF,KM,KSTA,KEND,LDONEM,KSPEC2V,PSPVORG,&
                 &PSPDIVG,PSPTG,PSPSPG)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,MYSETW   ,NPROCM   ,NPTRSV   ,NPTRSVF  ,NPSP
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : ROMEGA
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSIDG    ,&
            &LSITRIC  ,NSTART
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SCGMAP   ,SIRDEL   ,SIMO     ,SIMI     ,&
            &SIVP     ,SIHEG    ,SIHEG2   ,SITRICA  ,SITRICB  ,&
            &SITRICC  ,NLOSP    ,TDT      ,BETADT   ,VESL     ,&
            &XIDT     ,LIMPF    ,LVERFLT  ,REPSVFVO ,REPSVFDI ,&
            &NLEVVF
USE YOMLAP   , ONLY : NVALUE   ,NSE0     ,RLAPDI   ,RLAPIN
USE YOMGEM   , ONLY : RSTRET
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMJG    , ONLY : LFGNMI
USE YOMMASS  , ONLY : XMSPT0   ,GMASSI   ,GMASS0   ,GMASS9   ,&
            &LMASCOR  ,LMASPRT

#ifdef DOC

!**** *SPCSI* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSI(..)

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24 (before 1997 spcsi.F was part of spc.F)
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified DEC 1992 by K. YESSAD: decentering factor in semi-lag scheme.
!        Modified JAN 1994 by D GIARD: CDCONF='I'.
!        Modified JAN 1994 by K. YESSAD: semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        Modified 95-02-06 by C. Temperton: semi-implicit Coriolis term,
!           real/imag parts stored in conventional order in work arrays
!        K. YESSAD (MARCH 1995):
!            - Optimisation of semi-implicit scheme if variable decentering
!              and remove of IMSL routines.
!            - Use new array NSE0 (of YOMLAP) to define IS0.
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-04-16 by C. Temperton: "alternative averaging" in  
!                                           two-time-level scheme
!        Modified 96-05-16 by C. Temperton: new semi-implicit solver
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        Modified 12/12/96 by L.Isaksen: Merged with message passing
!                                        version. Renamed and recoded.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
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


! The use of nvalue must match the definition in sulap.F

! ---------------------------------------------------------------

IF(NCONF == 1.OR.NCONF == 101.OR.(NCONF == 151.AND.LNMIRQ)&
   &.OR.(NCONF == 151.AND.LJC).OR.(NCONF/100 == 1.AND.LFGNMI)&
   &.OR.NCONF == 131 &
   &.OR.NCONF == 301.OR.NCONF == 351.OR.NCONF == 401 &
   &.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)THEN

  IF (LDONEM) THEN
    IOFF=NPTRSVF(MYSETV)-1
  ELSE
    IOFF=NPTRSV(MYSETV)-1
  ENDIF
  ISPCOL=KEND-KSTA+1

!       To avoid interface blocks we copy data to local arrays

  IF (LIMPF.OR.LVERFLT) ZZSPVORG(1:NFLEVG,KSTA:KEND)=&
                              &PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (         KSTA:KEND)=PSPSPG (         KSTA:KEND)

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

!*       0.5   GLOBAL MASS CORRECTION.
!              -----------------------

    IF(LMASCOR) THEN
!           do mass correction for shared memory when KM=0 or
!                              for distributed memory on appropriate processor
      IF((LDONEM.AND.KM == 0.AND.NPSP == 1).OR.&
       &(.NOT.LDONEM.AND.MYSETW == NPROCM(0).AND.NPSP == 1)) THEN
        IF (NLOSP == 0) THEN
!                 ln(ps) : copy from XMSPT0=grid point average
          GMASS0=XMSPT0
        ELSEIF (NLOSP == 1) THEN
!                 ps : Copy (M=0,N=0) spectral coefficient
          GMASS0=PSPSPG(1)
        ENDIF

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

          IF (NLOSP == 0) THEN
            ZLNRAT=LOG(GMASS9/GMASSI)
            ZZSPSPG(KSTA)=PSPSPG(KSTA)-ZLNRAT
          ELSEIF (NLOSP == 1) THEN
            ZZSPSPG(KSTA)=GMASSI
          ENDIF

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

    IF (LSLAG) THEN
      IF (LTWOTL) THEN
        ZBDT=(_ONE_+VESL)*_HALF_*TDT*(_ONE_+XIDT)
      ELSE
        ZBDT=(_ONE_+VESL)*_HALF_*TDT*BETADT
      ENDIF
    ELSE
      ZBDT=_HALF_*TDT*BETADT
    ENDIF
    ZBDT2=(ZBDT*RSTRET)**2

!            Set up helper arrays for implicit Coriolis case

    IF (LIMPF) THEN
      ZEM=REAL(KM,JPRB)
      ZAL=_TWO_*ZBDT*ROMEGA*ZEM
      ILO=KM
      IF (KM == 0) THEN
        ZALPHA(0)=_ZERO_
        ZDENIM(0)=_ZERO_
        ZEPSI(0)=_ZERO_
        ILO=1
      ENDIF
      DO JL=ILO,NSMAX
        ZEN=REAL(JL,JPRB)
        ZALPHA(JL)=ZAL/(ZEN*(ZEN+_ONE_))
        ZDENIM(JL)=_ONE_/(_ONE_+ZALPHA(JL)**2)
        ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-_ONE_))
      ENDDO
      ZALPHA(NSMAX+1)=_ZERO_
      ZDENIM(NSMAX+1)=_ZERO_

      IF (KM == 0) THEN
        ZFPLUS(0)=_ZERO_
        ZFMINUS(0)=_ZERO_
      ENDIF
      ZF=_TWO_*ZBDT*ROMEGA
      DO JL=ILO,NSMAX-1
        ZEN=REAL(JL,JPRB)
        ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+_ONE_)
        ZFMINUS(JL)=ZF*(ZEN+_ONE_)*ZEPSI(JL)/ZEN
      ENDDO
      ZEN=REAL(NSMAX,JPRB)
      ZFPLUS(NSMAX)=_ZERO_
      ZFMINUS(NSMAX)=ZF*(ZEN+_ONE_)*ZEPSI(NSMAX)/ZEN
      ZFPLUS(NSMAX+1)=_ZERO_
      ZFMINUS(NSMAX+1)=_ZERO_
    ENDIF

!*        1.2  Computes right-hand side of Helmholtz equation.

    CALL SIGAM(1,NFLEVG,ZSDIV,ZZSPTG,ZZSPSPG,ISPCOL)

    IF (LSIDG) THEN
      IF (KM > 0) THEN
        DO JLEV=1,NFLEVG
          DO JSP=KSTA,KEND
            IN=NVALUE(JSP+IOFF)
            ZSDIV(JLEV,JSP)=RLAPIN(IN)*ZZSPDIVG(JLEV,JSP)&
             &-ZBDT*ZSDIV(JLEV,JSP)    
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG
          DO JSP=KSTA,KEND
            IN=NVALUE(JSP+IOFF)
            ZSDIV(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)&
             &-ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
          ENDDO
        ENDDO
      ENDIF
    ELSE

! Case of No Stretching

      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          ZSDIV(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)-ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO
    ENDIF

!        For implicit Coriolis case, multiply rhs of vorticity equn by INV[J]
!        Careful : LIMPF assumes all n-values are available !

    IF (LIMPF) THEN
      IF (KM > 0) THEN
        DO JLEV=1,NFLEVG
          DO JN=KM,NSMAX
            IRSP=KSTA+(JN-KM)*2
            IMSP=IRSP+1
            ZTEMP=ZDENIM(JN)*(ZZSPVORG(JLEV,IMSP)&
             &+ZALPHA(JN)*ZZSPVORG(JLEV,IRSP))
            ZZSPVORG(JLEV,IRSP)=ZDENIM(JN)*(ZZSPVORG(JLEV,IRSP)&
             &-ZALPHA(JN)*ZZSPVORG(JLEV,IMSP))
            ZZSPVORG(JLEV,IMSP)=ZTEMP
          ENDDO
        ENDDO
      ENDIF

!        Add [F] * result to rhs of Helmholtz equation

      DO JLEV=1,NFLEVG
        DO JN=KM+1,NSMAX
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZSDIV(JLEV,IRSP)=ZSDIV(JLEV,IRSP)&
           &+ ZFMINUS(JN)*ZZSPVORG(JLEV,IRSP-2)
          ZSDIV(JLEV,IMSP)=ZSDIV(JLEV,IMSP)&
           &+ ZFMINUS(JN)*ZZSPVORG(JLEV,IMSP-2)
        ENDDO
      ENDDO

      DO JLEV=1,NFLEVG
        DO JN=KM,NSMAX-1
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZSDIV(JLEV,IRSP)=ZSDIV(JLEV,IRSP)+ ZFPLUS(JN)*ZZSPVORG(JLEV,IRSP+2)
          ZSDIV(JLEV,IMSP)=ZSDIV(JLEV,IMSP)+ ZFPLUS(JN)*ZZSPVORG(JLEV,IMSP+2)
        ENDDO
      ENDDO
    ENDIF

!*        1.3  Solve Helmholtz equation

    IF (LSITRIC) THEN

! Tricky: The PE that owns wavenumber 0 starts at (m,n)=(1,1), so istart=3

      IF ((KM == 0.AND.LDONEM).OR.(MYSETW == NPROCM(0).AND..NOT.LDONEM)) THEN
        ISTART=KSTA+2
      ELSE
        ISTART=KSTA
      ENDIF
      CALL TRICSI(ZZSPDIVG(1,ISTART),ZSDIV(1,ISTART),&
       &SITRICA,SITRICB,SITRICC,SIRDEL,ISTART,KEND)
    ELSE

!           Current space --> vertical eigenmodes space.

      CALL MXMAOP(SIMI,1,NFLEVG,ZSDIV,1,NFLEVG,ZSDIVP,1,NFLEVG,&
       &NFLEVG,NFLEVG,ISPCOL)
      IF (LSIDG) THEN

!             Inversion of two tridiagonal systems (Helmholtz equation)
!                --> (SIMI*DIVprim(t+dt)).

!             Reorganisation of divergence

        IS0=NSE0(KM)
        IS02=0
        II=MIN(KM,1)+1
        ZSDIVPL(:,:,:)=_ZERO_
        ZSPDIVPL(:,:,:)=_ZERO_

        DO JN=KM,NSMAX
          ISE=KSTA+2*(JN-KM)
          ZSDIVPL(:,JN,1:2)=ZSDIVP(:,ISE:ISE+1)
        ENDDO
        IF (KM > 0) THEN

!               Inversion of a symmetric matrix.

          CALL MXTURS(NSMAX+1-KM,NFLEVG,NFLEVG,II,&
           &SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
           &ZSDIVPL,ZSPDIVPL)
        ELSE

!               Inversion of a non-symmetric matrix.

          CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,-2,.TRUE.,&
           &SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
           &ZSDIVPL,ZSPDIVPL)
          CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,3,.FALSE.,&
           &SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),&
           &SIHEG2(1,IS02+1,3),ZSDIVPL,ZSPDIVPL)
        ENDIF

        DO JN=KM,NSMAX
          ISE=KSTA+2*(JN-KM)
          ZSPDIVP(:,ISE:ISE+1)=ZSPDIVPL(:,JN,1:2)
        ENDDO
      ELSE

!             Case with NO Stretching :

        IF (LIMPF) THEN

!               Solve complex pentadiagonal system

          CALL SIMPLICO(KM,NSMAX,NFLEVG,NFLEVG,ZALPHA(KM),&
           &ZDENIM(KM),ZFPLUS(KM),ZFMINUS(KM),SIVP,RLAPDI(0),&
           &ZBDT2,ZSDIVP,ZSPDIVP)
        ELSE

!                 Inversion of a diagonal system (Helmholtz equation)
!                 --> (SIMI*DIVprim(t+dt)).

          DO JLEV=1,NFLEVG
            DO JSP=KSTA,KEND
              ZSPDIVP(JLEV,JSP)=ZSDIVP(JLEV,JSP)&
               &/(_ONE_-ZBDT2*SIVP(JLEV)*RLAPDI(NVALUE(JSP+IOFF)))
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!           Vertical eigenmodes space --> current space.

      CALL MXMAOP(SIMO,1,NFLEVG,ZSPDIVP,1,NFLEVG,ZZSPDIVG,1,&
       &NFLEVG,NFLEVG,NFLEVG,ISPCOL)
    ENDIF
    IF (LSIDG) THEN

!           ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GM**2 * DIVprim(t+dt)) .

      ZSDIVPL(:,:,:)=_ZERO_
      ZSPDIVPL(:,:,:)=_ZERO_

!           Reorganisation of ZSDIVP (Back to the USSR)

      DO JN=KM,NSMAX
        ISE=KSTA+2*(JN-KM)
        ZSDIVPL(:,JN,1:2)=ZZSPDIVG(:,ISE:ISE+1)
      ENDDO

!        ZSPDIV=(DIVprim(t+dt)) --> ZPSPDIVG=(GMBAR**2 * DIVprim(t+dt)).

      CALL MXPTMA(NSMAX+1-KM,NFLEVG,NFLEVG,II,SCGMAP(IS0+1,1),&
       &SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
       &SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
       &ZSDIVPL,ZSPDIVPL)

!           Reorganisation of ZSPDIVPL

      DO JN=KM,NSMAX
        ISE=KSTA+2*(JN-KM)
        ZHELP(:,ISE:ISE+1)=ZSPDIVPL(:,JN,1:2)
      ENDDO
    ELSE

!       ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GMBAR**2 * DIVprim(t+dt)) .

      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          ZHELP(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)*RSTRET*RSTRET
        ENDDO
      ENDDO

    ENDIF

!       If LSIDG:
!         (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
!                                 and [  nu * (GM**2 * DIVprim(t+dt)) ]
!       or if not LSIDG:
!         (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
!                                    and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]

    CALL SITNU(1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)

!*       1.4  Increment Temperature and surface pressure

    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
      ENDDO
    ENDDO

    DO JSP=KSTA,KEND
      ZZSPSPG(JSP)=ZZSPSPG(JSP)-ZBDT*ZSP(JSP)
    ENDDO

!*       1.5  Increment vorticity

    IF (LIMPF) THEN
      DO JLEV=1,NFLEVG
        IF (KM == 0) THEN
          DO JN=2,NSMAX
            IRSP=KSTA+(JN-KM)*2
            ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP)&
             &-ZDENIM(JN)*ZFMINUS(JN)*ZZSPDIVG(JLEV,IRSP-2)
          ENDDO
          DO JN=1,NSMAX-1
            IRSP=KSTA+(JN-KM)*2
            ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP)&
             &-ZDENIM(JN)*ZFPLUS(JN)*ZZSPDIVG(JLEV,IRSP+2)
          ENDDO
        ELSE
          DO JN=KM+1,NSMAX
            IRSP=KSTA+(JN-KM)*2
            IMSP=IRSP+1
            ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP)&
             &-ZDENIM(JN)*ZFMINUS(JN)*(ZZSPDIVG(JLEV,IRSP-2)&
             &-ZALPHA(JN)*ZZSPDIVG(JLEV,IMSP-2))
            ZZSPVORG(JLEV,IMSP)=ZZSPVORG(JLEV,IMSP)&
             &-ZDENIM(JN)*ZFMINUS(JN)*(ZZSPDIVG(JLEV,IMSP-2)&
             &+ZALPHA(JN)*ZZSPDIVG(JLEV,IRSP-2))
          ENDDO
          DO JN=KM,NSMAX-1
            IRSP=KSTA+(JN-KM)*2
            IMSP=IRSP+1
            ZZSPVORG(JLEV,IRSP)=ZZSPVORG(JLEV,IRSP)&
             &-ZDENIM(JN)*ZFPLUS(JN)*(ZZSPDIVG(JLEV,IRSP+2)&
             &-ZALPHA(JN)*ZZSPDIVG(JLEV,IMSP+2))
            ZZSPVORG(JLEV,IMSP)=ZZSPVORG(JLEV,IMSP)&
             &-ZDENIM(JN)*ZFPLUS(JN)*(ZZSPDIVG(JLEV,IMSP+2)&
             &+ZALPHA(JN)*ZZSPDIVG(JLEV,IRSP+2))
          ENDDO
        ENDIF
      ENDDO
    ENDIF

  ENDIF

  IF (LIMPF.OR.LVERFLT) PSPVORG(1:NFLEVG,KSTA:KEND)=&
                             &ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (         KSTA:KEND)=ZZSPSPG (         KSTA:KEND)


!*       1.6  VERTICAL FILTER
! 2-del-eta filter:  eps*f_(i-1) +(1-2*eps)*f_i + eps*f_(i+1)
! on VOR and DIV for levs 1 to NLEVVF


  IF (LVERFLT.AND.CDCONF == 'A') THEN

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

RETURN

END SUBROUTINE SPCSI
