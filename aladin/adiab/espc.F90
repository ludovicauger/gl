SUBROUTINE ESPC(CDCONF,KSTA,KEND,LDONEM,KSPEC2V,&
      &PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
      &PSPSVG,PSPSPDG,PSPSVDG,PSPSVDAUXG)

!**** *ESPC* - SPECTRAL SPACE COMPUTATIONS FOR DISTRIBUTED MEMORY
!              AND SHARED MEMORY  FOR ALADIN

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!       1/ semi-implicit correction
!       2/ spectral brake
!       3/ horizontal diffusion

!**   Interface.
!     ----------
!        *CALL* *ESPC(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
!                              KSPEC2V- wave space dimensioning
!                              PSPVORG- vorticity columns
!                              PSPDIVG- divergence columns
!                              PSPTG  - temperature columns
!                              PSPQG  - specific humidity columns
!                              PSPSPG - surface pressure
!                              PSPSVG - scalar tracer columns
!                              PSPSPDG- nhs pressure departure col.
!                              PSPSVDG- nhs vertical divergence col.
!                              PSPSVDAUXG- nhs auxiliary vert.divergence col.


!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Sylvie Malardel

!     Modifications.
!     --------------
!        Original : 92-03
!        Modified DEC 1992 by K. YESSAD: decentering factor in semi-lag scheme.
!                   95-02-27: Radmila Bubnova - nonhydrostatic dynamics
!                   96-02-01: Andras Horanyi - reordering of spectral arrays
!                                                  new multitasking
!        Modified : 96-05-?? S. Issara create ESPCDM
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 99-04-13 C. Fischer merge DM and SM routines
!        Modified : 99-11-10 M. Bellus add openMP directives
!        Modified : 00-04-10 C. Fischer change CDCONF='N'/'Y' to 'S'/'T'
!        Modified : 01-03-12 M. Szczech phasing->al15
!        Modified : 01-03-16 M. Szczech thermodynamcal ozone
!        Modified : 02-09-30 P. Smolikova - variable d4 in NH
!        Modified : 03-04-15 O. Spaniel - phasing CY26
!        Modified : 03-05-19 R. Ajjaji - correct OpenMP directives for IBM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  ,NSPEC2V
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NSPEC2   ,NUMP     ,LSPQ    ,&
            &LSPO3
USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,BETADT   ,&
            &SITR     ,SITRA   ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,&
            &LFREIN
USE YOMDYNA  , ONLY : NVDVAR
USE YOMVX    , ONLY : VMAX
USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
            &RDIQE    ,RDIO3E   ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
USE YOMLAP   , ONLY : NVALUE   ,MYMS
USE YEMLAP   , ONLY : NCPLM    ,RLEPDIM  ,NESM0    ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY


IMPLICIT NONE


CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KSTA,KEND,KSPEC2V
LOGICAL,INTENT(IN) :: LDONEM
REAL_B,INTENT(INOUT) :: PSPVORG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPDIVG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPTG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPQG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPO3G(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSPG(KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVG(NFLEVG,KSTA:KEND,NFPASS)
REAL_B,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVDAUXG(NFLEVG,KSTA:KEND)

! === END OF INTERFACE BLOCK ===
REAL_B :: ZSDIV(NFLEVG,KSTA:KEND)
REAL_B :: ZST(NFLEVG,KSTA:KEND)
REAL_B :: ZSP(KSTA:KEND)

REAL_B :: ZSVED(NFLEVG,KSTA:KEND),  ZR1D (NFLEVG,KSTA:KEND)
REAL_B :: ZSNHP(NFLEVG,KSTA:KEND),  ZR2D (NFLEVG,KSTA:KEND)
REAL_B :: ZSRHS(NFLEVG,KSTA:KEND),  ZWORK(NFLEVG,KSTA:KEND)


!     ZCFL   : CFL CRITERION
!     ZCFLSV : CFL CRITERION DEVIDED BY (MAX WIND*MAP FACTOR)
REAL_B :: ZCFL(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, IN, INBMATP, IOFF, ISP, ISPCOL, JLEV, JSP, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZBDT, ZBTCM, ZBTCMH, ZCC, ZCFLSV, ZDT, ZFACFR, ZRRT



! The use of nvalue must match the definition in suelap.F

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
ISPCOL=KEND-KSTA+1


!*       1.    Semi-implicit spectral computations
!              ------------------------------------
IF (CDCONF == 'A' .OR. CDCONF == 'I'.OR.&
 &CDCONF == 'S' .OR. CDCONF == 'T') THEN

!*      1.1  Computes right-hand side of Helmholtz equation


  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZBDT=(_ONE_+VESL)*_HALF_*TDT*(_ONE_+XIDT)
    ELSE
      ZBDT=(_ONE_+VESL)*_HALF_*TDT*BETADT
    ENDIF
  ELSE
    ZBDT=_HALF_*TDT*BETADT
  ENDIF
  ZRRT =  _ONE_/(RD*SITR)
  ZCC  =  RCPD/RCVD
  ZBTCM=  ZBDT*ZBDT*RD*SITR*ZCC*RSTRET*RSTRET
  ZBTCMH= ZBTCM*RG*RG*ZRRT*ZRRT

  IF(LNHDYN) THEN
    CALL SIDD(1,NFLEVG,ZSDIV,ZSVED,PSPSPDG,PSPTG,PSPSPG,ISPCOL)
  ELSE
    CALL SIGAM(1,NFLEVG,ZSDIV,PSPTG,PSPSPG,ISPCOL)
  ENDIF

  DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZSDIV(JLEV,JSP)=PSPDIVG(JLEV,JSP)-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO

  IF(LNHDYN) THEN
    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        ZR2D (JLEV,JSP)=PSPSVDG(JLEV,JSP)-ZBDT*ZSVED(JLEV,JSP)
        ZR1D (JLEV,JSP)=ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO
    CALL SEVE (1,NFLEVG,ZR1D,ZSRHS,ISPCOL)
    CALL SITNU(1,NFLEVG,ZR1D,ZST,ZSP,ISPCOL)
    CALL SEVE (1,NFLEVG,ZST,ZWORK,ISPCOL)
    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
        ZSVED(JLEV,JSP)=ZR2D(JLEV,JSP)-ZBTCM*ZR2D(JLEV,JSP)*RLEPDIM(ISP)
      ENDDO
    ENDDO
    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        ZSRHS(JLEV,JSP)=ZBTCMH*(SITR/SITRA)*&
	 &(ZSRHS(JLEV,JSP)-ZWORK(JLEV,JSP))+&
	 &ZSVED(JLEV,JSP)
      ENDDO
    ENDDO
  ENDIF

!*       1.2  Solve Helmholtz equation

!        Current space --> vertical eigenmodes space.


  DO JSP=KSTA,KEND,4
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    INBMATP=2*MIN(1,IM)+2
    IF(LNHDYN) THEN
      CALL MXMAOP(SIEHEL(1,1,ISP),1,NFLEVG,ZSRHS(1,JSP),1,&
       &NFLEVG,PSPSVDG(1,JSP),1,NFLEVG,NFLEVG,&
       &NFLEVG,INBMATP)
    ELSE
      CALL MXMAOP(SIEHEL(1,1,ISP),1,NFLEVG,ZSDIV(1,JSP),1,&
       &NFLEVG,PSPDIVG(1,JSP),1,NFLEVG,NFLEVG,&
       &NFLEVG,INBMATP)
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    DO JSP=KSTA,KEND
      ZSP(JSP) = _ZERO_
    ENDDO
    CALL SIGAM(1,NFLEVG,ZWORK,PSPSVDG,ZSP,ISPCOL)

    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZSRHS(JLEV,JSP)=(PSPSVDG(JLEV,JSP)*RD*ZCC &
         &-ZWORK(JLEV,JSP))*SITR*ZBDT*ZBDT*&
         &RLEPDIM(ISP)+ZR1D(JLEV,JSP)
      ENDDO
    ENDDO

    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        PSPDIVG(JLEV,JSP)=ZSRHS(JLEV,JSP) /(_ONE_- ZBTCM*RLEPDIM(ISP))
      ENDDO
    ENDDO

    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        ZWORK(JLEV,JSP)=PSPDIVG(JLEV,JSP)*RSTRET*RSTRET
      ENDDO
    ENDDO

    CALL SIPTP(1,NFLEVG,ZWORK,PSPSVDG,ZSNHP,ZST,ZSP,ISPCOL)

    IF (NVDVAR == 4) THEN
      DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
        DO JSP=KSTA,KEND
          PSPSVDAUXG(JLEV,JSP)=PSPSVDAUXG(JLEV,JSP)+PSPSVDG(JLEV,JSP)
        ENDDO
      ENDDO
    ENDIF

  ELSE

    CALL SITNU(1,NFLEVG,PSPDIVG,ZST,ZSP,ISPCOL)
  ENDIF

!*       1.3  Increment Temperature and surface pressure

  IF(LNHDYN) THEN
    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        PSPTG (JLEV,JSP) =PSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
        PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)-ZBDT*ZSNHP(JLEV,JSP)
      ENDDO
    ENDDO
#ifdef SX4
!cdir nodep
#endif
    DO JSP=KSTA,KEND
      PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)
    ENDDO

  ELSE
    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        PSPTG(JLEV,JSP)=PSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)*(RSTRET*RSTRET)
      ENDDO
    ENDDO
#ifdef SX4
!cdir nodep
#endif
    DO JSP=KSTA,KEND
      PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)*(RSTRET*RSTRET)
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*           2.  Spectral "brake"

!                ----------------

IF (CDCONF == 'A' .OR. CDCONF == 'I') THEN

  IF (LFREIN) THEN
    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        IM=MVALUE(JSP+IOFF)
        IN=NVALUE(JSP+IOFF)
        ZCFLSV=ABS(TSTEP)*_TWO_*RPI*SQRT((REAL(IN+2,JPRB)&
         &/(ELY))**2+(REAL(IM+2,JPRB)&
         &/(ELX))**2)
        ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
        ZFACFR= _ONE_/(_ONE_+RFREIN*MAX(_ZERO_,ZCFL(JLEV)-FLCCRI))
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)*ZFACFR
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)*ZFACFR
        PSPTG  (JLEV,JSP)=(PSPTG (JLEV,JSP)+RCORDIT(JLEV)*&
         &PSPSPG(JSP)*RFREIN*MAX(_ZERO_,ZCFL(JLEV)-FLCCRI))&
         &*ZFACFR
        IF(LSPQ) THEN
          PSPQG(JLEV,JSP)=PSPQG(JLEV,JSP)*ZFACFR
        ENDIF
        IF(LSPO3) THEN
          PSPO3G(JLEV,JSP)=PSPO3G(JLEV,JSP)*ZFACFR
        ENDIF
      ENDDO
    ENDDO
  ENDIF
ENDIF


!*       3.    Horizontal diffusion
!              --------------------

IF (CDCONF == 'A') THEN

  ZDT=ABS(TDT)
CALL GSTATS(1031,0)
!$OMP PARALLEL&
!$OMP& PRIVATE(JLEV,JSP,IN,IM,ISP,JVAR)

!$OMP DO
  DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(_ONE_+ZDT*RDIVORE(JLEV,ISP))

      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(_ONE_+ZDT*RDIDIVE(JLEV,ISP))

      PSPTG  (JLEV,JSP)=(PSPTG  (JLEV,JSP)&
       &+RCORDIT(JLEV)*PSPSPG(JSP)*ZDT*RDITE(JLEV,ISP))&
       &/(_ONE_+ZDT*RDITE(JLEV,ISP))

      IF(LSPQ) THEN
        PSPQG(JLEV,JSP)=PSPQG(JLEV,JSP)/(_ONE_+ZDT*RDIQE(JLEV,ISP))
      ENDIF
      IF(LSPO3) THEN
        PSPO3G(JLEV,JSP)=PSPO3G(JLEV,JSP)/(_ONE_+ZDT*RDIO3E(JLEV,ISP))
      ENDIF
      IF(LNHDYN) THEN
        PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)/(_ONE_+ZDT*RDIPDE(JLEV,ISP))
        PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(_ONE_+ZDT*RDIVDE(JLEV,ISP))
      ENDIF
    ENDDO
  ENDDO
!$OMP END DO

!$OMP DO
#ifdef SX4
!cdir nodep
#endif
  DO JSP=KSTA,KEND
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    PSPSPG (JSP)=PSPSPG (JSP)/(_ONE_+ZDT*RDISPE(ISP))
  ENDDO
!$OMP END DO

!*            3.1.1     SCALAR VARIABLES DIFFUSION

!$OMP DO
  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
#ifdef SX4
!cdir nodep
#endif
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        PSPSVG (JLEV,JSP,JVAR)=PSPSVG (JLEV,JSP,JVAR)&
         &/(_ONE_+ZDT*RDISVE(JLEV,ISP))
      ENDDO
    ENDDO
  ENDDO
!$OMP END DO

!$OMP END PARALLEL
CALL GSTATS(1031,1)
ENDIF


RETURN
END SUBROUTINE ESPC
