SUBROUTINE SPCHOR(CDCONF,KSTA,KEND,PSPVOR,PSPDIV,PSPT,&
                  &PSPQ,PSPO3,PSPSV,PSPSP,PSPAUX)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NPTRLL   ,MYLEVS   ,NPSP
USE YOMDIM   , ONLY : NFLEVG   ,NFLEVL   ,NFTHER   ,NFPASS   ,NSMAX    ,&
            &NUMP    ,LSPQ     ,LSPO3
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LFULLIMP
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,&
            &RDIO3    ,&
            &RDISV    ,RDISP    ,RCORDIT  ,RDHU     ,TDT      ,&
            &FLCCRI   ,RFREIN   ,LFREIN
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,&
            &RLAPDI   ,RLAPIN   ,RLGRIDFAC
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMVX    , ONLY : VMAX
USE YOMPPW   , ONLY : NFPP3E
USE YOMNUD   , ONLY : NFNUDG   ,NTNUDG   ,LNUDG    ,LNUDDI   ,&
            &LNUDLP   ,LNUDSH   ,LNUDSV   ,LNUDTE   ,LNUDVO   ,&
            &XNUDDI   ,XNUDLP   ,XNUDSH   ,XNUDSV   ,XNUDTE   ,&
            &XNUDVO
USE YOMSNU   , ONLY : XPNUDG   ,TNUDTE   ,TNUDSH   ,TNUDDI   ,&
            &TNUDVO   ,TNUDSV   ,TNUDLP

#ifdef DOC

!     ------------------------------------------------------------------

!**** *SPCHOR* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHOR(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  
!                              KSTA    - First column processed
!                              KEND    - Last columns processed
!                              PSPVOR - Vorticity columns
!                              PSPDIV - Divergence columns
!                              PSPT   - Temperature columns
!                              PSPQ   - Humidity columns
!                              PSPO3  - Thermodynamical ozone columns
!                              PSPSV  - Passive Scalar columns
!                              PSPSP  - Surface Pressure
!                              PSPAUX - Auxiliary Fields


!     Method.
!     -------
!        SPCHOR  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETW only,
!                and NFLEVL depends on MYSETV only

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
!        Original   : 87-11-24 (before 1997 spchor.F was part of spc.F)
!        R. EL Khatib 93-05-10: Spectral "brake"
!        D GIARD (Jan 1994): CDCONF='I'.
!        K. Yessad (Jan 1994): semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        K. Yessad and R. El Khatib 94-02-18:
!                         Harmonisation of enhanced diffusions (LFREIN).
!        K. Yessad (April 1994): Unified horizontal diffusion scheme.
!        M. Hamrud 94-06-20: upper air grid-point file
!        M. Tolstykh 94-09-08: modified decentering in semi-Lag scheme
!        L. Isaksen 95-06-06: Reordering of spectral arrays
!        K. YESSAD (Nov 1995): removal of HDC horizontal diffusion scheme.
!        M. Hortal 96-04-25: CDCONF='F' for filtering spectral fields
!        L. Isaksen 96-05-05: NFLEV --> NFLEVG  for consistency only
!        M. Deque 96-07-03 : Nudging
!        M. Tolstykh 96-10-14: Fourier space horizontal diffusion
!        L. Isaksen 96-12-12: Merged with message passing version.
!                             Renamed and recoded. Based on J. Latour version
!        R. EL Khatib 00-12-04 spectral enhanced diff. from the jet level to the top
!        M. Szczech 00-04-18: Add horizontal diffusion for thermodynamic ozon
!        M. Tolstykh 02-02-12: No diffusion on the work sphere if
!                              Fourier diffusion is chosen
!        K. YESSAD 03-04-16: bug correction in call MXTURHD.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN)    :: KSTA,KEND

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)    :: PSPVOR(:,:)
REAL_B,INTENT(INOUT)    :: PSPDIV(:,:)
REAL_B,INTENT(INOUT)    :: PSPT  (:,:)
REAL_B,INTENT(INOUT)    :: PSPQ  (:,:)
REAL_B,INTENT(INOUT)    :: PSPO3 (:,:)
REAL_B,INTENT(INOUT)    :: PSPSV (:,:,:)
REAL_B,INTENT(INOUT)    :: PSPSP (:)
REAL_B,INTENT(INOUT)    :: PSPAUX(:,:,:)

! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZSPX(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
REAL_B :: ZSPY(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
REAL_B :: ZREF(KSTA:KEND)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IL, ILEV, ILEV0, ILEVG, ILL, IM, IN, &
             &INUM_TH, INUM_T, INUM_Q, INUM_O3, &
             &IS0, JLEV, JMLOC, JN, JSE, JSP, JSTEP, JV, &
             &JVAR

! * LOCAL REAL SCALARS:
REAL_B :: ZCFL, ZDT, ZFACFR, ZFACT, ZLAPDI, ZLAPIN, ZUSNUD,ZVMAX

!     ------------------------------------------------------------------

!  ILEV0 is the ordinal of the first level for this processor
!  in the interval 1:NFLEVG

ILEV0=NPTRLL(MYSETV) - 1

!  The use of NVALUE must match the definition in sulap.F
!  NVALUE is the value of N for the index given (1:NSPEC2)

! * Indices for ZSPX and ZSPY (part containing thermodynamic variables):
INUM_TH=1
INUM_T=INUM_TH
IF (LSPQ) THEN
  INUM_TH=INUM_TH+1
  INUM_Q=INUM_TH
ENDIF
IF (LSPO3) THEN
  INUM_TH=INUM_TH+1
  INUM_O3=INUM_TH
ENDIF

!     ------------------------------------------------------------------

IF (NCONF == 1 &
   &.OR.NCONF == 131.OR.NCONF == 401 &
   &.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)THEN

  IF (CDCONF == 'A'.OR.CDCONF == 'I'.OR.(LFULLIMP.AND.CDCONF.EQ.'T')) THEN


!*        1.    SPECIAL ENHANCED HORIZONTAL DIFFUSION.
!              --------------------------------------

    IF (LFREIN) THEN

      IF (NFLEVL == NFLEVG) THEN
        ZVMAX=_ZERO_
      ELSE
        CALL ABOR1('SPCHOR : LFREIN not coded for V-level distribution')
      ENDIF
      DO JLEV=NFLEVL,1,-1
        ILEVG=ILEV0+JLEV
        ZVMAX=MAX(ZVMAX,VMAX(ILEVG))
!       So the diffusion will be applied from the "jet" level to the top
!OCL NOVREC
        DO JSP=KSTA,KEND
          ZCFL=ABS(TDT*_HALF_)*SQRT(ABS(RLAPDI(NVALUE(JSP))))*&
           &ZVMAX
          ZFACFR= _ONE_/(_ONE_+RFREIN*MAX(_ZERO_,ZCFL-FLCCRI))
          PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)*ZFACFR
          PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)*ZFACFR
          PSPT  (JLEV,JSP)=(PSPT (JLEV,JSP)+RCORDIT(ILEVG)*&
           &PSPSP(JSP)*RFREIN*MAX(_ZERO_,ZCFL-FLCCRI))*ZFACFR
          IF(LSPQ) THEN
            PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)*ZFACFR
          ENDIF
          IF(LSPO3) THEN
            PSPO3(JLEV,JSP)=PSPO3(JLEV,JSP)*ZFACFR
          ENDIF
        ENDDO
      ENDDO

      DO JVAR=1,NFPASS
        IF (NFLEVL == NFLEVG) THEN
          ZVMAX=_ZERO_
        ELSE
          CALL ABOR1('SPCHOR : LFREIN not coded for V-level distribution')
        ENDIF
        DO JLEV=NFLEVL,1,-1
        ILEVG=ILEV0+JLEV
        ZVMAX=MAX(ZVMAX,VMAX(ILEVG))
!       So the diffusion will be applied from the "jet" level to the top
!OCL NOVREC
          DO JSP=KSTA,KEND
            IN=NVALUE(JSP)
            ZCFL=ABS(TDT*_HALF_)*SQRT(ABS(RLAPDI(IN)))*ZVMAX
            ZFACFR= _ONE_/(_ONE_+RFREIN*MAX(_ZERO_,ZCFL-FLCCRI))
            PSPSV(JLEV,JSP,JVAR)=PSPSV(JLEV,JSP,JVAR)*ZFACFR
          ENDDO
        ENDDO
      ENDDO

    ENDIF


!     ------------------------------------------------------------------

!*        2.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------

    IF (CDCONF == 'A'.OR.LFULLIMP) THEN

      IF (NOPGMR == 0) THEN

!           3.1  Horizontal diffusion on computational sphere.


        ZDT=ABS(TDT)
CALL GSTATS(1031,0)
!$OMP  PARALLEL&
!$OMP& PRIVATE(JLEV,ILEVG,JSP,IN,JVAR)

!$OMP DO
        DO JSP=KSTA,KEND
!OCL NOVREC
          DO JLEV=1,NFLEVL
            ILEVG=ILEV0+JLEV
            IN=NVALUE(JSP)
            PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)/(_ONE_+ZDT*RDIVOR(JLEV,IN))
            PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)/(_ONE_+ZDT*RDIDIV(JLEV,IN))
            PSPT  (JLEV,JSP)=(PSPT  (JLEV,JSP)&
             &+RCORDIT(ILEVG)*PSPSP(JSP)*ZDT*RDITG(ILEVG,IN))&
             &/(_ONE_+ZDT*RDITG(ILEVG,IN))
            IF(LSPQ) THEN
              PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)/(_ONE_+ZDT*RDIQ(JLEV,IN))
            ENDIF
            IF(LSPO3) THEN
              PSPO3(JLEV,JSP)=PSPO3(JLEV,JSP)/(_ONE_+ZDT*RDIO3(JLEV,IN))
            ENDIF
          ENDDO
        ENDDO
!$OMP END DO

!$OMP DO
!OCL NOVREC
        DO JSP=KSTA,KEND
          PSPSP(JSP)=PSPSP(JSP)/(_ONE_+ZDT*RDISP(NVALUE(JSP)))
        ENDDO
!$OMP END DO


IF(.NOT.LFULLIMP)THEN
!$OMP DO
        DO JSP=KSTA,KEND
          DO JVAR=1,NFPASS
!OCL NOVREC
            DO JLEV=1,NFLEVL
              PSPSV (JLEV,JSP,JVAR)=PSPSV (JLEV,JSP,JVAR)&
               &/(_ONE_+ZDT*RDISV(JLEV,NVALUE(JSP)))
            ENDDO
          ENDDO
        ENDDO
!$OMP END DO
ENDIF

!$OMP END PARALLEL
CALL GSTATS(1031,1)

      ELSEIF (NOPGMR == 2) THEN

!             4.2  Unified horizontal diffusion scheme.

        ZSPX(:,:,:)=_ZERO_
        ZSPY(:,:,:)=_ZERO_

        DO JMLOC=1,NUMP

          IM=MYMS(JMLOC)

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            ZLAPIN=RLAPIN(JN)
            DO JLEV=1,NFLEVL
              ILEVG=ILEV0+JLEV
              ZSPX(JLEV         ,JN,1)=PSPVOR(JLEV,JSE  )*ZLAPIN
              ZSPX(JLEV         ,JN,2)=PSPVOR(JLEV,JSE+1)*ZLAPIN
              ZSPX(JLEV+  NFLEVL,JN,1)=PSPDIV(JLEV,JSE  )*ZLAPIN
              ZSPX(JLEV+  NFLEVL,JN,2)=PSPDIV(JLEV,JSE+1)*ZLAPIN
              ZSPX(JLEV+(1+INUM_T)*NFLEVL,JN,1)=PSPT(JLEV,JSE  )&
               &-RCORDIT(ILEVG)*PSPSP(JSE  )
              ZSPX(JLEV+(1+INUM_T)*NFLEVL,JN,2)=PSPT(JLEV,JSE+1)&
               &-RCORDIT(ILEVG)*PSPSP(JSE+1)
              IF (LSPQ) THEN
                ZSPX(JLEV+(1+INUM_Q)*NFLEVL,JN,1)=PSPQ(JLEV,JSE  )
                ZSPX(JLEV+(1+INUM_Q)*NFLEVL,JN,2)=PSPQ(JLEV,JSE+1)
              ENDIF
              IF (LSPO3) THEN
                ZSPX(JLEV+(1+INUM_O3)*NFLEVL,JN,1)=PSPO3(JLEV,JSE  )
                ZSPX(JLEV+(1+INUM_O3)*NFLEVL,JN,2)=PSPO3(JLEV,JSE+1)
              ENDIF
            ENDDO
          ENDDO

          DO JVAR=1,NFPASS
            IL=NFLEVL*(2+NFTHER+JVAR-1)
            DO JLEV=1,NFLEVL
              DO JN=IM,NSMAX
                JSE=NASM0(IM)+2*(JN-IM)
                ZSPX(JLEV+IL,JN,1)=PSPSV (JLEV,JSE  ,JVAR)
                ZSPX(JLEV+IL,JN,2)=PSPSV (JLEV,JSE+1,JVAR)
              ENDDO
            ENDDO
          ENDDO

          ILL=NFLEVL*(2+NFTHER+NFPASS)+1
          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            ZSPX(ILL,JN,1)=PSPSP(JSE  )
            ZSPX(ILL,JN,2)=PSPSP(JSE+1)
          ENDDO


          IS0=NSE0(IM)
          CALL MXTURHD(NSMAX+1-IM,ILL,ILL,-2,.TRUE.,&
           &RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),&
           &ZSPX(1,IM,1),ZSPY(1,IM,1))
          CALL MXTURHD(NSMAX+1-IM,ILL,ILL,3,.FALSE.,&
           &RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),&
           &ZSPX(1,IM,1),ZSPY(1,IM,1))


          IF (IM > 0) THEN
            CALL MXTURHD(NSMAX+1-IM,ILL,ILL,-2,.TRUE.,&
             &RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),&
             &ZSPX(1,IM,2),ZSPY(1,IM,2))
            CALL MXTURHD(NSMAX+1-IM,ILL,ILL,3,.FALSE.,&
             &RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),&
             &ZSPX(1,IM,2),ZSPY(1,IM,2))
          ENDIF

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            ZLAPDI=RLAPDI(JN)
            DO JLEV=1,NFLEVL
              ILEVG=ILEV0+JLEV
              PSPVOR(JLEV,JSE  )=ZSPY(JLEV       ,JN,1)*ZLAPDI
              PSPVOR(JLEV,JSE+1)=ZSPY(JLEV       ,JN,2)*ZLAPDI
              PSPDIV(JLEV,JSE  )=ZSPY(JLEV+NFLEVL,JN,1)*ZLAPDI
              PSPDIV(JLEV,JSE+1)=ZSPY(JLEV+NFLEVL,JN,2)*ZLAPDI
              PSPT(JLEV,JSE  )=ZSPY(JLEV+(1+INUM_T)*NFLEVL,JN,1)&
               &+RCORDIT(ILEVG)*ZSPY(ILL,JN,1)
              PSPT(JLEV,JSE+1)=ZSPY(JLEV+(1+INUM_T)*NFLEVL,JN,2)&
               &+RCORDIT(ILEVG)*ZSPY(ILL,JN,2)
              IF (LSPQ) THEN
                PSPQ(JLEV,JSE  )=ZSPY(JLEV+(1+INUM_Q)*NFLEVL,JN,1)
                PSPQ(JLEV,JSE+1)=ZSPY(JLEV+(1+INUM_Q)*NFLEVL,JN,2)
              ENDIF
              IF (LSPO3) THEN
                PSPO3(JLEV,JSE  )=ZSPY(JLEV+(1+INUM_O3)*NFLEVL,JN,1)
                PSPO3(JLEV,JSE+1)=ZSPY(JLEV+(1+INUM_O3)*NFLEVL,JN,2)
              ENDIF
            ENDDO
          ENDDO

          DO JVAR=1,NFPASS
            IL=NFLEVL*(2+NFTHER+JVAR-1)
            DO JN=IM,NSMAX
              JSE=NASM0(IM)+2*(JN-IM)
              DO JLEV=1,NFLEVL
                PSPSV (JLEV,JSE  ,JVAR)=ZSPY(JLEV+IL,JN,1)
                PSPSV (JLEV,JSE+1,JVAR)=ZSPY(JLEV+IL,JN,2)
              ENDDO
            ENDDO
          ENDDO

          DO JN=IM,NSMAX
            JSE=NASM0(IM)+2*(JN-IM)
            PSPSP(JSE  )=ZSPY(ILL,JN,1)
            PSPSP(JSE+1)=ZSPY(ILL,JN,2)
          ENDDO

        ENDDO

      ENDIF

    ENDIF


!     ------------------------------------------------------------------

!*       3     NUDGING.
!              --------

    IF ((LFULLIMP.OR.CDCONF == 'A').AND.LNUDG) THEN

!           TEMPERATURE

      IF(LNUDTE)THEN
        ZUSNUD=_ONE_/(_ONE_+XNUDTE)
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF (ILEV >= NTNUDG) THEN
            ZREF(:)=_ZERO_
            DO JSTEP=1,NFNUDG
              DO JSP=KSTA,KEND
                ZREF(JSP)=ZREF(JSP)+TNUDTE(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
              ENDDO
            ENDDO

            DO JSP=KSTA,KEND
              PSPT(JLEV,JSP)=(PSPT(JLEV,JSP)+XNUDTE*ZREF(JSP))*ZUSNUD
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!           SPECIFIC HUMIDITY

      IF(LNUDSH)THEN
        ZUSNUD=_ONE_/(_ONE_+XNUDSH)
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF (ILEV >= NTNUDG) THEN
            ZREF(:)=_ZERO_
            DO JSTEP=1,NFNUDG
              DO JSP=KSTA,KEND
                ZREF(JSP)=ZREF(JSP)+TNUDSH(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
              ENDDO
            ENDDO

            DO JSP=KSTA,KEND
              PSPQ(JLEV,JSP)=(PSPQ(JLEV,JSP)+XNUDSH*ZREF(JSP))*ZUSNUD
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!                              VORTICITY

      IF(LNUDVO)THEN
        ZUSNUD=_ONE_/(_ONE_+XNUDVO)
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF (ILEV >= NTNUDG) THEN
            ZREF(:)=_ZERO_
            DO JSTEP=1,NFNUDG
              DO JSP=KSTA,KEND
                ZREF(JSP)=ZREF(JSP)+TNUDVO(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
              ENDDO
            ENDDO

            DO JSP=KSTA,KEND
              PSPVOR(JLEV,JSP)=(PSPVOR(JLEV,JSP)+XNUDVO*ZREF(JSP))*ZUSNUD
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!                              DIVERGENCE

      IF(LNUDDI)THEN
        ZUSNUD=_ONE_/(_ONE_+XNUDDI)
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF (ILEV >= NTNUDG) THEN
            ZREF(:)=_ZERO_
            DO JSTEP=1,NFNUDG
              DO JSP=KSTA,KEND
                ZREF(JSP)=ZREF(JSP)+TNUDDI(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
              ENDDO
            ENDDO

            DO JSP=KSTA,KEND
              PSPDIV(JLEV,JSP)=(PSPDIV(JLEV,JSP)+XNUDDI*ZREF(JSP))*ZUSNUD
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!                              SCALAR VARIABLES

      IF(LNUDSV)THEN
        ZUSNUD=_ONE_/(_ONE_+XNUDSV)
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF (ILEV >= NTNUDG) THEN
            DO JVAR=1,NFPASS
              ZREF(:)=_ZERO_
              DO JSTEP=1,NFNUDG
                DO JSP=KSTA,KEND
                  ZREF(JSP)=ZREF(JSP)+&
                   &TNUDSV(JSP,JLEV,JVAR,JSTEP)*XPNUDG(JSTEP)
                ENDDO
              ENDDO

              DO JSP=KSTA,KEND
                PSPSV(JLEV,JSP,JVAR)=(PSPSV(JLEV,JSP,JVAR)&
                 &+XNUDSV*ZREF(JSP))*ZUSNUD
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!                              SURFACE PRESSURE

      IF(LNUDLP.AND.NPSP == 1)THEN
        ZUSNUD=_ONE_/(_ONE_+XNUDLP)
        ZREF(:)=_ZERO_
        DO JSTEP=1,NFNUDG
          DO JSP=KSTA,KEND
            ZREF(JSP)=ZREF(JSP)+TNUDLP(JSP,JSTEP)*XPNUDG(JSTEP)
          ENDDO
        ENDDO
        DO JSP=KSTA,KEND
          PSPSP(JSP)=(PSPSP(JSP)+XNUDLP*ZREF(JSP))*ZUSNUD
        ENDDO
      ENDIF

    ENDIF

  ENDIF

!     ------------------------------------------------------------------

!*        4.   SMOOTHING OF AUX FIELDS FOR LINEAR GRID CASE.
!              --------------------------------------------

  IF (CDCONF == 'F') THEN
    IF (MYPROC == 1) WRITE(NULOUT,*) ' FIELDS IN PRESS. FILTERED'
    DO JV=1,NFPP3E
      DO JLEV=1,NFLEVL
!OCL NOVREC
        DO JSP=KSTA,KEND
          ZFACT=RLGRIDFAC(NVALUE(JSP))
          PSPAUX(JLEV,JSP,JV)=PSPAUX(JLEV,JSP,JV)*ZFACT
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPCHOR
