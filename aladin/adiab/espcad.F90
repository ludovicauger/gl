SUBROUTINE ESPCAD(CDCONF,KSTA,KEND,LDONEM,KSPEC2V,&
 & PSPVORG,PSPDIVG,PSPTG,PSPGFL,PSPSPG,&
 & PSPSPDG,PSPSVDG)  

!**** *ESPCAD* - SPECTRAL SPACE COMPUTATIONS FOR DISTRIBUTED MEMORY
!              AND SHARED MEMORY  FOR ALADIN - ADJOINT

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!       3/ horizontal diffusion
!       2/ spectral enhanced diffusion
!       1/ semi-implicit correction

!**   Interface.
!     ----------
!        *CALL* *ESPCAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
!                              KSPEC2V- wave space dimensioning
!                              PSPVORG- sensitivity to vorticity - columns
!                              PSPDIVG- sens. to divergence - columns
!                              PSPTG  - sens. to temperature - columns
!                              PSPGFL - GFL
!                              PSPSPG - sens. to surface pressure
!                              PSPSPDG- sens. to nhs pressure departure - col.
!                              PSPSVDG- sens. to nhs vertical divergence - col.

!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!                   96-02-15 reordering of spectral arrys, multitasking change
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 99-04-20 C. Fischer recode a DM/SM transparent routine
!                            and code non-hydrostatic first draft (not tested !)
!        Modified : 99-11-10 C. Fischer debug NHS/AD
!        Modified : 00-04-10 C. Fischer change CDCONF='N'/'Y' to 'S'/'T'
!        Modified : 03-04-15 O. Spaniel - phasing CY26 
!        Modified : 03-05-19 R. Ajjaji - correct OpenMP directives for IBM
!        Modified : 03-09-26 A. Bogatchev -  introducing GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD: diffusion for SLHD + cleanings.

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,LSPT
USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,BETADT   ,&
 & SITR     ,SITRA   ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,&
 & LFREIN  
USE YOMVX    , ONLY : VMAX
USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE ,RDIPDE   ,RDIVDE   ,RDISPE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY :     RLEPDIM  ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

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
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)

REAL(KIND=JPRB) :: ZSVED(NFLEVG,KSTA:KEND),  ZR1D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSNHP(NFLEVG,KSTA:KEND),  ZR2D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSRHS(NFLEVG,KSTA:KEND),  ZWORK(NFLEVG,KSTA:KEND)

!     ZCFL   : CFL CRITERION
!     ZCFLSV : CFL CRITERION DEVIDED BY (MAX WIND*MAP FACTOR)
REAL(KIND=JPRB) :: ZCFL(NFLEVG)

INTEGER(KIND=JPIM) :: IM, IN, INBMATP, IOFF, ISP, ISPCOL, JLEV, JSP, JGFL

REAL(KIND=JPRB) :: ZBDT, ZBTCM, ZBTCMH, ZCC, ZCFLSV, ZDT, ZFACFR, ZRRT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "sevead.intfb.h"
#include "siddad.intfb.h"
#include "sigamad.intfb.h"
#include "siptpad.intfb.h"
#include "sitnuad.intfb.h"

! The use of nvalue must match the definition in suelap.F

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
ISPCOL=KEND-KSTA+1

!     ------------------------------------------------------------------

!*       3.    Horizontal diffusion
!              --------------------

IF (CDCONF == 'A') THEN

  ZDT=ABS(TDT)
  CALL GSTATS(1035,0)

!$OMP PARALLEL&
!$OMP& PRIVATE(JSP,JLEV,IN,IM,JGFL,ISP)
  ! * Log(prehyds):
  #ifdef SX4
!cdir nodep
  #endif
!$OMP DO SCHEDULE(STATIC)
  DO JSP=KSTA,KEND
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    PSPSPG (JSP)=PSPSPG (JSP)/(1.0_JPRB+ZDT*RDISPE(ISP))
  ENDDO
!$OMP END DO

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

    ! * Temperature:
    IF (LSPT) THEN
      DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
        PSPSPG (JSP)=PSPSPG (JSP) +&
         & RCORDIT(JLEV)*PSPTG(JLEV,JSP)*ZDT*RDITE(JLEV,ISP)&
         & /(1.0_JPRB+ZDT*RDITE(JLEV,ISP))  
        PSPTG  (JLEV,JSP)=PSPTG  (JLEV,JSP)/(1.0_JPRB+ZDT*RDITE(JLEV,ISP))
      ENDDO
    ENDIF

    ! * NH variables:
    IF (LNHDYN) THEN
      DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
        PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIPDE(JLEV,ISP))
        PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP))
      ENDDO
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

!$OMP END PARALLEL

  CALL GSTATS(1035,1)

ENDIF

!     ------------------------------------------------------------------

!*           2.  Spectral "enhanced diffusion"

!                ----------------

!     BE CAREFUL WITH LFREIN BECAUSE VMAX MIGHT NOT BE WELL DEFINED
!     IN CPGAD, CPGTL, SCAN2HAD, SCAN2HTL

IF (CDCONF == 'A' .OR. CDCONF == 'I') THEN

  IF (LFREIN) THEN
    DO JSP=KSTA,KEND
      IM=MVALUE(JSP+IOFF)
      IN=NVALUE(JSP+IOFF)
      ZCFLSV=ABS(TDT*0.5_JPRB)*2.0_JPRB*RPI*&
       & SQRT((REAL(IN+2,JPRB)/(ELY))**2+(REAL(IM+2,JPRB)/(ELX))**2)  
      ! * VOR,DIV:
      DO JLEV=1,NFLEVG
        ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
        ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL(JLEV)-FLCCRI))
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)*ZFACFR
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)*ZFACFR
      ENDDO
      ! * Temperature:
      IF (LSPT) THEN
        DO JLEV=1,NFLEVG
          ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
          ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL(JLEV)-FLCCRI))
          PSPSPG(JSP)=PSPSPG(JSP) +&
           & RCORDIT(JLEV)*PSPTG(JLEV,JSP)*&
           & RFREIN*MAX(0.0_JPRB,ZCFL(JLEV)-FLCCRI)&
           & *ZFACFR  
          PSPTG  (JLEV,JSP)=PSPTG  (JLEV,JSP)*ZFACFR
        ENDDO
      ENDIF
      ! * GFL variables:
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LSP) THEN
          DO JLEV=1,NFLEVG
            ZCFL(JLEV)=ZCFLSV*VMAX(JLEV)
            ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL(JLEV)-FLCCRI))
            PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP) = &
             & PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP)*ZFACFR   
          ENDDO
        ENDIF
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       1.    Semi-implicit spectral computations
!              ------------------------------------

IF (CDCONF == 'A' .OR. CDCONF == 'I'.OR.&
   & CDCONF == 'S' .OR. CDCONF == 'T') THEN  

  ZST   = 0.0_JPRB
  ZSNHP = 0.0_JPRB
  ZSP   = 0.0_JPRB
  ZWORK = 0.0_JPRB
  ZSRHS = 0.0_JPRB
  ZR1D  = 0.0_JPRB
  ZSDIV = 0.0_JPRB
  ZSVED = 0.0_JPRB
  ZR2D  = 0.0_JPRB

!*       1.3  Increment Temperature and surface pressure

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
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*PSPTG(JLEV,JSP)
        ZSNHP(JLEV,JSP)=ZSNHP(JLEV,JSP)-ZBDT*PSPSPDG(JLEV,JSP)
      ENDDO
    ENDDO
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZSP(JSP)=ZSP(JSP)-ZBDT*PSPSPG(JSP)
    ENDDO

  ELSE
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*PSPTG(JLEV,JSP)*(RSTRET*RSTRET)
      ENDDO
    ENDDO
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZSP(JSP)=ZSP(JSP)-ZBDT*PSPSPG(JSP)*(RSTRET*RSTRET)
    ENDDO
  ENDIF

!*       1.2  Solve Helmholtz equation

  IF(LNHDYN) THEN

    CALL SIPTPAD(1,NFLEVG,ZWORK,PSPSVDG,ZSNHP,ZST,ZSP,ISPCOL)

    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZWORK(JLEV,JSP)*RSTRET*RSTRET
        ZWORK(JLEV,JSP)=0.0_JPRB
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
        ZSRHS(JLEV,JSP)=ZSRHS(JLEV,JSP)+&
         & PSPDIVG(JLEV,JSP) /&
         & (1.0_JPRB- ZBTCM*RLEPDIM(ISP))  
        PSPDIVG(JLEV,JSP)=0.0_JPRB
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
        PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)+ZSRHS(JLEV,JSP)&
         & *RD*ZCC*SITR*ZBDT*ZBDT*RLEPDIM(ISP)  
        ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)-ZSRHS(JLEV,JSP)&
         & *SITR*ZBDT*ZBDT*RLEPDIM(ISP)  
        ZR1D(JLEV,JSP)=ZR1D(JLEV,JSP)+ZSRHS(JLEV,JSP)
        ZSRHS(JLEV,JSP)=0.0_JPRB
      ENDDO
    ENDDO

    CALL SIGAMAD(1,NFLEVG,ZWORK,PSPSVDG,ZSP,ISPCOL)
    DO JSP=KSTA,KEND
      ZSP(JSP) = 0.0_JPRB
    ENDDO

  ELSE

    CALL SITNUAD(1,NFLEVG,PSPDIVG,ZST,ZSP,ISPCOL)
  ENDIF

!        Current space --> vertical eigenmodes space.

  DO JSP=KSTA,KEND,4
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    INBMATP=2*MIN(1,IM)+2
    IF(LNHDYN) THEN
      CALL MXMAOP(SIEHEL(1,1,ISP),NFLEVG,1,PSPSVDG(1,JSP),1,&
       & NFLEVG,ZSRHS(1,JSP),1,NFLEVG,NFLEVG,&
       & NFLEVG,INBMATP)  
    ELSE
      CALL MXMAOP(SIEHEL(1,1,ISP),NFLEVG,1,PSPDIVG(1,JSP),1,&
       & NFLEVG,ZSDIV(1,JSP),1,NFLEVG,NFLEVG,&
       & NFLEVG,INBMATP)  
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    PSPSVDG(:,:)=0.0_JPRB
  ELSE
    PSPDIVG(:,:)=0.0_JPRB
  ENDIF

!*      1.1  Computes right-hand side of Helmholtz equation

  IF(LNHDYN) THEN
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)-ZSRHS(JLEV,JSP)*ZBTCMH*(SITR/SITRA)
        ZSVED(JLEV,JSP)=ZSVED(JLEV,JSP)+ZSRHS(JLEV,JSP)
        ZSRHS(JLEV,JSP)=ZSRHS(JLEV,JSP)*ZBTCMH*(SITR/SITRA)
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
        ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
        ZR2D(JLEV,JSP)=ZR2D(JLEV,JSP)+ZSVED(JLEV,JSP)*&
         & (1.0_JPRB-ZBTCM*RLEPDIM(ISP))  
        ZSVED(JLEV,JSP)=0.0_JPRB
      ENDDO
    ENDDO
    CALL SEVEAD (1,NFLEVG,ZST,ZWORK,ISPCOL)
    CALL SITNUAD(1,NFLEVG,ZR1D,ZST,ZSP,ISPCOL)
    CALL SEVEAD (1,NFLEVG,ZR1D,ZSRHS,ISPCOL)
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)+ZR2D(JLEV,JSP)
        ZSVED(JLEV,JSP)=ZSVED(JLEV,JSP)-ZR2D(JLEV,JSP)*ZBDT
        ZSDIV(JLEV,JSP)=ZSDIV(JLEV,JSP)+ZR1D(JLEV,JSP)
        ZR2D(JLEV,JSP)=0.0_JPRB
        ZR1D(JLEV,JSP)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZSDIV(JLEV,JSP)
      ZSDIV(JLEV,JSP)=-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO

  IF(LNHDYN) THEN
    CALL SIDDAD(1,NFLEVG,ZSDIV,ZSVED,PSPSPDG,PSPTG,PSPSPG,ISPCOL)
  ELSE
    CALL SIGAMAD(1,NFLEVG,ZSDIV,PSPTG,PSPSPG,ISPCOL)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCAD
