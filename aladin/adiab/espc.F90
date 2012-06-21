SUBROUTINE ESPC(CDCONF,KSTA,KEND,LDONEM,KSPEC2V,&
 & PSPVORG,PSPDIVG,PSPTG,PSPGFL,PSPSPG,&
 & PSPSPDG,PSPSVDG,PSPSVDAUXG)  

!**** *ESPC* - SPECTRAL SPACE COMPUTATIONS FOR DISTRIBUTED MEMORY
!              AND SHARED MEMORY  FOR ALADIN

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!       1/ semi-implicit correction
!       2/ spectral enhanced diffusion
!       3/ horizontal diffusion

!**   Interface.
!     ----------
!        *CALL* *ESPC(...)

!        Explicit arguments :  CDCONF    - configuration of work (see doc.)
!        --------------------  KSTA      - first column processed
!                              KEND      - last column processed
!                              LDONEM    - T if only one m if processed
!                              KSPEC2V   - wave space dimensioning
!                              PSPVORG   - vorticity columns
!                              PSPDIVG   - divergence columns
!                              PSPTG     - temperature columns
!                              PSPGFL    - GFL
!                              PSPSPG    - surface pressure
!                              PSPSPDG   - nhs pressure departure col.
!                              PSPSVDG   - nhs vertical divergence col.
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
!        Modified : 98-11-21 R. El Khatib
!         - set BACK NCPLM, NPME as global adresses
!        Modified : 99-04-13 C. Fischer merge DM and SM routines
!        Modified : 99-11-10 M. Bellus add openMP directives
!        Modified : 00-04-10 C. Fischer change CDCONF='N'/'Y' to 'S'/'T'
!        Modified : 01-03-12 M. Szczech phasing->al15
!        Modified : 01-03-16 M. Szczech thermodynamcal ozone
!        Modified : 02-09-30 P. Smolikova - variable d4 in NH
!        Modified : 03-04-15 O. Spaniel - phasing CY26
!        Modified : 03-05-19 R. Ajjaji - correct OpenMP directives for IBM
!        Modified : 03-09-26 A. Bogatchev -  introducing of GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!        F. Vana  : Nov-2004 - additional diffusion for the VD when SLHD
!        Modified : 04-11-15 K. Yessad: update the enhanced diffusion
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,LSPT
USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TDT      ,BETADT   ,&
 & SITR     ,SITRA   ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,&
 & LFREIN  
USE YOMDYNA  , ONLY : NVDVAR   ,LSLHD
USE YOMVX    , ONLY : VMAXBELOW
USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE  ,RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE   ,RDSDIVE ,&
 & RDSVDE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : RLEPDIM  ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    
USE YOMCT3   , ONLY : LSPC_FROM_DI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDONEM 
INTEGER(KIND=JPIM)               :: KSPEC2V ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDAUXG(NFLEVG,KSTA:KEND) 
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)

REAL(KIND=JPRB) :: ZSVED(NFLEVG,KSTA:KEND),  ZR1D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSNHP(NFLEVG,KSTA:KEND),  ZR2D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSRHS(NFLEVG,KSTA:KEND),  ZWORK(NFLEVG,KSTA:KEND)

!     ZCFL   : CFL CRITERION
REAL(KIND=JPRB) :: ZCFL
REAL(KIND=JPRB) :: ZVMAX

INTEGER(KIND=JPIM) :: IM, IN, INBMATP, IOFF, ISP, ISPCOL, JLEV, JSP, JGFL
INTEGER(KIND=JPIM) :: ILEVG

REAL(KIND=JPRB) :: ZBDT, ZBTCM, ZBTCMH, ZCC, ZDT, ZFACFR, ZRRT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "seve.intfb.h"
#include "sidd.intfb.h"
#include "sigam.intfb.h"
#include "siptp.intfb.h"
#include "sitnu.intfb.h"

! The use of nvalue must match the definition in suelap.F

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
ISPCOL=KEND-KSTA+1

!     ------------------------------------------------------------------

!*       1.    Semi-implicit spectral computations
!              ------------------------------------
IF (CDCONF == 'A' .OR. CDCONF == 'I'.OR.&
   & CDCONF == 'S' .OR. CDCONF == 'T') THEN  

!*      1.1  Computes right-hand side of Helmholtz equation

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*(1.0_JPRB+XIDT)
    ELSE
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*BETADT
    ENDIF
  ELSE
    ZBDT=0.5_JPRB*TDT*BETADT
  ENDIF
  ZRRT =  1.0_JPRB/(RD*SITR)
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
         & (ZSRHS(JLEV,JSP)-ZWORK(JLEV,JSP))+&
         & ZSVED(JLEV,JSP)  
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
       & NFLEVG,PSPSVDG(1,JSP),1,NFLEVG,NFLEVG,&
       & NFLEVG,INBMATP)  
    ELSE
      CALL MXMAOP(SIEHEL(1,1,ISP),1,NFLEVG,ZSDIV(1,JSP),1,&
       & NFLEVG,PSPDIVG(1,JSP),1,NFLEVG,NFLEVG,&
       & NFLEVG,INBMATP)  
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    DO JSP=KSTA,KEND
      ZSP(JSP) = 0.0_JPRB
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
         & -ZWORK(JLEV,JSP))*SITR*ZBDT*ZBDT*&
         & RLEPDIM(ISP)+ZR1D(JLEV,JSP)  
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
        PSPDIVG(JLEV,JSP)=ZSRHS(JLEV,JSP) /(1.0_JPRB- ZBTCM*RLEPDIM(ISP))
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

!*           2.  Spectral "enhanced diffusion"
!                -----------------------------

IF (CDCONF == 'A' .OR. CDCONF == 'I') THEN

  IF (LFREIN) THEN
    DO JLEV=1,NFLEVG
      ILEVG=JLEV
      ZVMAX=VMAXBELOW(ILEVG)
      ! * VOR,DIV:
!OCL NOVREC
      DO JSP=KSTA,KEND
        IM=MVALUE(JSP+IOFF)
        IN=NVALUE(JSP+IOFF)
        ZCFL=ABS(TDT*0.5_JPRB)*2.0_JPRB*RPI*&
         & SQRT((REAL(IN+2,JPRB)/(ELY))**2+(REAL(IM+2,JPRB)/(ELX))**2)*ZVMAX
        ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL-FLCCRI))
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)*ZFACFR
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)*ZFACFR
      ENDDO
      ! * Temperature:
      IF (LSPT) THEN
!OCL NOVREC
        DO JSP=KSTA,KEND
          IM=MVALUE(JSP+IOFF)
          IN=NVALUE(JSP+IOFF)
          ZCFL=ABS(TDT*0.5_JPRB)*2.0_JPRB*RPI*&
           & SQRT((REAL(IN+2,JPRB)/(ELY))**2+(REAL(IM+2,JPRB)/(ELX))**2)*ZVMAX
          ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL-FLCCRI))
          PSPTG(JLEV,JSP)=(PSPTG(JLEV,JSP)+RCORDIT(ILEVG)*&
           & PSPSPG(JSP)*RFREIN*MAX(0.0_JPRB,ZCFL-FLCCRI))*ZFACFR
        ENDDO
      ENDIF
      ! * NH variables:
      IF (LNHDYN) THEN
!OCL NOVREC
        DO JSP=KSTA,KEND
          IM=MVALUE(JSP+IOFF)
          IN=NVALUE(JSP+IOFF)
          ZCFL=ABS(TDT*0.5_JPRB)*2.0_JPRB*RPI*&
           & SQRT((REAL(IN+2,JPRB)/(ELY))**2+(REAL(IM+2,JPRB)/(ELX))**2)*ZVMAX
          ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL-FLCCRI))
          PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)*ZFACFR
          PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)*ZFACFR
        ENDDO
      ENDIF
      ! * GFL variables:
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LSP) THEN
!OCL NOVREC
          DO JSP=KSTA,KEND
            IM=MVALUE(JSP+IOFF)
            IN=NVALUE(JSP+IOFF)
            ZCFL=ABS(TDT*0.5_JPRB)*2.0_JPRB*RPI*&
             &SQRT((REAL(IN+2,JPRB)/(ELY))**2+(REAL(IM+2,JPRB)/(ELX))**2)*ZVMAX
            ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL-FLCCRI))
            PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP) = &
             & PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP)*ZFACFR
          ENDDO
        ENDIF
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    Horizontal diffusion
!              --------------------

IF (CDCONF == 'A') THEN

  ZDT=ABS(TDT)
  CALL GSTATS(1031,0)

!$OMP PARALLEL&
!$OMP& PRIVATE(JLEV,JSP,IN,IM,ISP)

!$OMP DO SCHEDULE(STATIC)
  DO JSP=KSTA,KEND

    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN

    ! * VOR,DIV:
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVORE(JLEV,ISP))
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIDIVE(JLEV,ISP))
    ENDDO
    IF (LSLHD.AND.LSPC_FROM_DI) THEN
      ! * Additional diffusion done in the direct integration only.
      DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVORE(JLEV,ISP))
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSDIVE(JLEV,ISP))
      ENDDO
    ENDIF

    ! * Temperature:
    IF (LSPT) THEN
      DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
        PSPTG  (JLEV,JSP)=(PSPTG  (JLEV,JSP)&
         & +RCORDIT(JLEV)*PSPSPG(JSP)*ZDT*RDITE(JLEV,ISP))&
         & /(1.0_JPRB+ZDT*RDITE(JLEV,ISP))  
      ENDDO
    ENDIF

    ! * NH variables:
    IF(LNHDYN) THEN
      DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
        PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIPDE(JLEV,ISP))
        PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP))
      ENDDO
      IF (LSLHD.AND.LSPC_FROM_DI) THEN
      ! * Additional diffusion of VD done in the direct integration only.
        DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
          PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVDE(JLEV,ISP))
        ENDDO
      ENDIF
    ENDIF

    ! * GFL variables:
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LSP) THEN
        DO JLEV=1,NFLEVG
          PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP) = &
           & PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP)/ &
           & (1.0_JPRB+ZDT*RDIGFLE(JLEV,ISP,YGFLC(JGFL)%MPSP))  
        ENDDO
      ENDIF
    ENDDO 

  ENDDO
!$OMP END DO

!$OMP DO SCHEDULE(STATIC)
  ! * Log(prehyds):
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    PSPSPG (JSP)=PSPSPG (JSP)/(1.0_JPRB+ZDT*RDISPE(ISP))
  ENDDO
!$OMP END DO
!$OMP END PARALLEL

  CALL GSTATS(1031,1)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPC',1,ZHOOK_HANDLE)
END SUBROUTINE ESPC
