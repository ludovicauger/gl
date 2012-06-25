SUBROUTINE ESPNHSI_GEOGW(&
 ! --- INPUT -----------------------------------------------------------------
 & CDCONF,KM,KMLOC,KSTA,KEND,LDONEM,&
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG,PSPSPDG,PSPSVDG)  

!**** *ESPNHSI_GEOGW* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN
!                       SEMI-IMPLICIT SCHEME ((Phi-gw) NH MODEL)

! !! The structure of ESPNHSI_GEOGW must remain very close to SPNHSI_GEOGW !!
!    The only differences between ESPNHSI_GEOGW and SPNHSI_GEOGW
!    are the following ones:
!    * use of RLEPDIM instead of RLAPDI.
!    * use of RLEPINM instead of RLAPIN.
!    * for geometries with significant variations of the mapping factor M,
!      use the ALADIN designed option LESIDG instead of LSIDG.
!    * LIMPF currently not coded; this option has probably a sense for LAM
!      domains where the zonal coordinate exactly follows geographic latitudes,
!      and only in this case.

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!        semi-implicit correction for Phi-gw NH model

!**   Interface.
!     ----------
!        *CALL* *ESPNHSI_GEOGW(...)

!        Explicit arguments :
!        --------------------
!         INPUT:
!          CDCONF    - configuration of work (see doc.)
!          KM        - Zonal wavenumber
!          KMLOC     - Zonal wavenumber (DM-local numbering)
!          KSTA      - first column processed
!          KEND      - last column processed
!          LDONEM    - T if only one m if processed

!         INOUT:
!          PSPVORG   - Vorticity columns
!          PSPDIVG   - divergence columns
!          PSPTG     - temperature columns
!          PSPSPG    - surface pressure
!          PSPSPDG   - pressure departure variable (i.e. Phi) columns
!          PSPSVDG   - vertical divergence variable (i.e. gw) columns

!     Method.
!     -------
!       See documentation about semi-implicit scheme.

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Karim YESSAD (CNRM/GMAP)

!     Modifications.
!     --------------
!       Original: Dec 2007 
!       I. Santos, I. Martinez: (Mar 2010). Variable map factor for RTM.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YEMDIM   , ONLY : NISNAX
USE YOMCST   , ONLY : RD       ,RG       ,RCVD     ,RCPD
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL
USE YOMDYN   , ONLY : SIMO     ,SIMI     ,SIFACI   ,&
 & SIVP     ,SIHEG    ,SIHEG2   ,SITR     ,SITRA    ,&
 & TDT      ,BETADT   ,VESL     ,&
 & XIDT     ,LIMPF    ,LVERFLT  ,REPSVFVO ,REPSVFDI ,NLEVVF
USE YEMDYN   , ONLY : ESCGMAP  ,LESIDG
USE YOMLAP   , ONLY : NVALUE   ,NSE0L 
USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM  ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YOMCVER  , ONLY : LVFE_DBCS,LVFE_DBCT,LVFE_DERIB

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KM
INTEGER(KIND=JPIM),INTENT(IN)    :: KMLOC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
LOGICAL           ,INTENT(IN)    :: LDONEM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPDG(:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDG(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPVORG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPDIVG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPTG  (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPG (       KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPDG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSVDG(NFLEVG,KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZHELP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(NFLEVG,KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIVPL (NFLEVG,KM:NSMAX,4)
REAL(KIND=JPRB) :: ZSPDIVPL(NFLEVG,KM:NSMAX,4)

REAL(KIND=JPRB) :: ZPD(0:NSMAX), ZPE(0:NSMAX), ZPF(0:NSMAX)

REAL(KIND=JPRB) :: ZW1(0:NFLEVG+1,KSTA:KEND)
REAL(KIND=JPRB) :: ZW2(0:NFLEVG+1,KSTA:KEND)
REAL(KIND=JPRB) :: ZW3(0:NFLEVG+1,KSTA:KEND)
REAL(KIND=JPRB) :: ZIN(0:NFLEVG+1,KSTA:KEND)
REAL(KIND=JPRB) :: ZD_STST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZGW_STST(NFLEVG,KSTA:KEND)

INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, ISPCOL, JLEV, JSP, &
 & ISE, II, JN, IS0, IS02

REAL(KIND=JPRB) :: ZBDT, ZBDT2
REAL(KIND=JPRB) :: ZCOEF, ZCOEG

LOGICAL :: LL3D,LLDOSI,LLDOVERFLT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "mxmaop.h"
END INTERFACE

#include "mxptma.h"
#include "mxture.h"
#include "mxturs.h"

#include "abor1.intfb.h"
#include "sitnu.intfb.h"
#include "sivderi.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSI_GEOGW',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LL3D=(NCONF == 1.OR.NCONF == 131.OR.NCONF == 302.OR.NCONF == 401 &
 & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)
LLDOSI=LL3D.AND.(CDCONF == 'A'.OR.CDCONF == 'I'.OR.&
 & CDCONF == 'S' .OR. CDCONF == 'T')
LLDOVERFLT=LL3D.AND.LVERFLT.AND.CDCONF == 'A'

! LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).

IF (LIMPF) CALL ABOR1(' ESPNHSI_GEOGW: LIMPF=T not yet available in ALADIN')

!     ------------------------------------------------------------------

!*       1.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
  IF (LIMPF.OR.LVERFLT) ZZSPVORG(1:NFLEVG,KSTA:KEND)=&
   & PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (         KSTA:KEND)=PSPSPG (         KSTA:KEND)
  ZZSPSPDG(1:NFLEVG,KSTA:KEND)=PSPSPDG(1:NFLEVG,KSTA:KEND)
  ZZSPSVDG(1:NFLEVG,KSTA:KEND)=PSPSVDG(1:NFLEVG,KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

IF (LLDOSI) THEN
 
  !*        2.1  Preliminary initialisations.
 
  IF (LDONEM) THEN
    IOFF=NPTRSVF(MYSETV)-1
  ELSE
    IOFF=NPTRSV(MYSETV)-1
  ENDIF
  ISPCOL=KEND-KSTA+1

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*BETADT*(1.0_JPRB+XIDT)
    ELSE
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*BETADT
    ENDIF
  ELSE
    ZBDT=0.5_JPRB*TDT*BETADT
  ENDIF
  ZBDT2=(ZBDT*RSTRET)**2

  !*        2.2  Set up helper arrays for implicit Coriolis case.

  ! LIMPF=T not yet coded in ALADIN.

  !*        2.3  Computes right-hand side of Helmholtz equation.

  !        Compute (sivderi+1) ZZSPTG, (sivderi+1) ZZSPSPDG,
  !        sivderi(sivderi+1) ZZSPSPDG.

  ! Constant upper BC; constant lower BC.
  ZIN(1:NFLEVG,KSTA:KEND)=ZZSPTG(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZIN(1,KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=ZIN(NFLEVG,KSTA:KEND)
  CALL SIVDERI(ISPCOL,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZW1)

  ! Constant upper BC; lower BC=0 (OK at least for (NPDVAR,NVDVAR)=(3,5)).
  ! k.y.: I don't know what lower BC to put if (NPDVAR,NVDVAR)/=(3,5).
  ZIN(1:NFLEVG,KSTA:KEND)=ZZSPSPDG(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZIN(1,KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=0.0_JPRB
  CALL SIVDERI(ISPCOL,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZW2)

  ! Constant upper BC; lower BC=0 (OK at least for (NPDVAR,NVDVAR)=(3,5)).
  ! k.y.: I don't know what lower BC to put if (NPDVAR,NVDVAR)/=(3,5).
  ZIN(1:NFLEVG,KSTA:KEND)=ZW2(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZIN(1,KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=0.0_JPRB
  CALL SIVDERI(ISPCOL,0,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZW3)

  !        Compute D'** and g*W**.

  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZD_STST(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)-ZBDT*RLEPDIM(ISP)* &
       & (RD*SITR*ZZSPSPG(JSP)+RD*ZZSPTG(JLEV,JSP)+ZW2(JLEV,JSP))
      ZGW_STST(JLEV,JSP)=ZZSPSVDG(JLEV,JSP)+ZBDT*(RG*RG/(RD*SITRA))* &
       & (RD*ZW1(JLEV,JSP)+ZW3(JLEV,JSP))
    ENDDO
  ENDDO
  
  !        Compute the RHS

  ! BC OK at least for (NPDVAR,NVDVAR)=(3,5), for term ZZSPSVDG.
  ! k.y.: I don't know what lower BC to put if (NPDVAR,NVDVAR)/=(3,5).
  ZIN(1:NFLEVG,KSTA:KEND)=ZGW_STST(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZZSPSVDG(1,KSTA:KEND)+ZBDT*(RG*RG/SITRA)*ZZSPTG(1,KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=ZBDT*(RG*RG/SITRA)*ZZSPTG(NFLEVG,KSTA:KEND)
  CALL SIVDERI(ISPCOL,0,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZW1)

  ZCOEF=((RD*SITR)/(RCVD*SITRA))+1.0_JPRB
  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZW2(JLEV,JSP)=ZBDT*(ZCOEF*ZW1(JLEV,JSP)+ZGW_STST(JLEV,JSP))
    ENDDO
  ENDDO
  
  CALL MXMAOP(SIFACI,1,NFLEVG,ZW2(1:NFLEVG,KSTA:KEND),1,NFLEVG,ZSDIV,1,NFLEVG, &
   & NFLEVG,NFLEVG,ISPCOL)

  IF (LESIDG) THEN
    !  km such as "n always >0": zsdiv=rlepinm*zd_stst-zbdt*zsdiv
    !  km such as "n can be 0": zsdiv=zd_stst-zbdt*rlepdim*zsdiv
    IF (KM > 0) THEN
      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSDIV(JLEV,JSP)=RLEPINM(ISP)*ZD_STST(JLEV,JSP)&
           & -ZBDT*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSDIV(JLEV,JSP)=ZD_STST(JLEV,JSP)&
           & -ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO
    ENDIF
    DO JN=0,NSMAX
      ZPD(JN)=ESCGMAP(1)
      ZPE(JN)=ESCGMAP(2)
      ZPF(JN)=ESCGMAP(3)
    ENDDO

  ELSE

    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZSDIV(JLEV,JSP)=ZD_STST(JLEV,JSP)-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO

  ENDIF

  ! some LIMPF=T code here: LIMPF=T not yet coded in ALADIN.

  !*        2.4  Solve Helmholtz equation

  !        Current space --> vertical eigenmodes space.

  CALL MXMAOP(SIMI,1,NFLEVG,ZSDIV,1,NFLEVG,ZSDIVP,1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)

  IF (LESIDG) THEN
    ! - memory transfer zsdivp -> zsdivpl
    ! - km such as "n always >0": call to MXTURS, result in zspdivpl
    ! - km such as "n can be 0": two calls to MXTURE, result in zspdivpl
    ! - memory transfer zspdivpl -> zspdivp
    IS0=NSE0L(KMLOC)
    IS02=0
    IF (KM == 0) THEN
      II = 2
    ELSE
      II = 4
    ENDIF
    ZSDIVPL(:,:,:)=0.0_JPRB
    ZSPDIVPL(:,:,:)=0.0_JPRB

    DO JN=0,NISNAX(KM)
      ISE=KSTA+4*JN
      ZSDIVPL(:,JN,1:4)=ZSDIVP(:,ISE:ISE+3)
    ENDDO
    IF (KM > 0) THEN

      !               Inversion of a symmetric matrix.

      CALL MXTURS(NISNAX(KM)+1,NFLEVG,NFLEVG,II,&
       & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
       & ZSDIVPL,ZSPDIVPL)
    ELSE

      !               Inversion of a non-symmetric matrix.

      CALL MXTURE(NISNAX(KM)+1,NFLEVG,NFLEVG,II,-2,.TRUE.,&
       & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
       & ZSDIVPL,ZSPDIVPL)
      CALL MXTURE(NISNAX(KM)+1,NFLEVG,NFLEVG,II,3,.FALSE.,&
       & SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),&
       & SIHEG2(1,IS02+1,3),ZSDIVPL,ZSPDIVPL)
    ENDIF

    DO JN=0,NISNAX(KM)
      ISE=KSTA+4*JN
      ZSPDIVP(:,ISE:ISE+3)=ZSPDIVPL(:,JN,1:4)
    ENDDO
  ELSE

    !             Case with NO Stretching :

    IF (LIMPF) THEN
      ! LIMPF not yet coded in ALADIN.
    ELSE

      !                 Inversion of a diagonal system (Helmholtz equation)
      !                 --> (SIMI*DIVprim(t+dt)).

      DO JLEV=1,NFLEVG
!cdir nodep
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSPDIVP(JLEV,JSP)=ZSDIVP(JLEV,JSP)&
           & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*RLEPDIM(ISP))
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  !           Vertical eigenmodes space --> current space.

  CALL MXMAOP(SIMO,1,NFLEVG,ZSPDIVP,1,NFLEVG,ZZSPDIVG,1,&
   & NFLEVG,NFLEVG,NFLEVG,ISPCOL)

  IF (LESIDG) THEN
    ! - set zsdivpl and zspdivpl to zero.
    ! - memory transfer zzspdivg -> zsdivpl
    ! - call to MXPTMA: zspdivpl=(M**2)*zsdivpl
    ! - zhelp=zsdivpl
    ZSDIVPL(:,:,:)=0.0_JPRB
    ZSPDIVPL(:,:,:)=0.0_JPRB

    !           Reorganisation of ZSDIVP (Back to the USSR)

    DO JN=0,NISNAX(KM)
      ISE=KSTA+4*JN
      ZSDIVPL(:,JN,1:4)=ZZSPDIVG(:,ISE:ISE+3)
    ENDDO

    !        ZSPDIV=(DIVprim(t+dt)) --> ZPSPDIVG=(GMBAR**2 * DIVprim(t+dt)).

    CALL MXPTMA(NISNAX(KM)+1,NFLEVG,NFLEVG,II,&
     & ZPD, ZPE,ZPF, ZPE,ZPF,&
     & ZSDIVPL,ZSPDIVPL)

    !           Reorganisation of ZSPDIVPL

    DO JN=0,NISNAX(KM)
      ISE=KSTA+4*JN
      ZHELP(:,ISE:ISE+3)=ZSPDIVPL(:,JN,1:4)
    ENDDO

  ELSE

    !       ZZSPDIVG=(DIVprim(t+dt)) --> ZHELP=(GMBAR**2 * DIVprim(t+dt)) .
    !       where GMBAR=max(M)

    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        ZHELP(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)*RSTRET*RSTRET
      ENDDO
    ENDDO

  ENDIF

  !*       2.5  Increment g*w.

  CALL SITNU(1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)

  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZW1(JLEV,JSP)=ZSP(JSP)-(RCPD/(RD*SITR))*ZST(JLEV,JSP)
    ENDDO
  ENDDO

  ! Upper BC: ZST=0; lower BC: ZW1=0.
  ZIN(1:NFLEVG,KSTA:KEND)=ZW1(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZSP(KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=0.0_JPRB
  CALL SIVDERI(ISPCOL,2,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZW3)

  ! Constant upper BC; constant lower BC.
  ZIN(1:NFLEVG,KSTA:KEND)=ZHELP(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZIN(1,KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=ZIN(NFLEVG,KSTA:KEND)
  CALL SIVDERI(ISPCOL,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZW2)

  ZCOEF=(RG*RG*RD*SITR)/(RCVD*SITRA)
  ZCOEG=(RG*RG*SITR)/SITRA
  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZW2(JLEV,JSP)=ZGW_STST(JLEV,JSP) &
       & -ZBDT*ZBDT*(ZCOEF*ZW2(JLEV,JSP)-ZCOEG*ZW3(JLEV,JSP))
    ENDDO
  ENDDO

  CALL MXMAOP(SIFACI,1,NFLEVG,ZW2(1:NFLEVG,KSTA:KEND),1,NFLEVG, &
   & ZZSPSVDG,1,NFLEVG,NFLEVG,NFLEVG,ISPCOL)

  !*       2.6  Increment Phi.

  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZZSPSPDG(JLEV,JSP)=ZZSPSPDG(JLEV,JSP) &
       & +ZBDT*(ZZSPSVDG(JLEV,JSP)+RD*SITR*ZW1(JLEV,JSP))
    ENDDO
  ENDDO

  !*       2.7  Increment Temperature.

  ! Constant upper BC; lower BC=0 (OK at least for (NPDVAR,NVDVAR)=(3,5)).
  ! k.y.: I don't know what lower BC to put if (NPDVAR,NVDVAR)/=(3,5).
  ZIN(1:NFLEVG,KSTA:KEND)=ZZSPSVDG(1:NFLEVG,KSTA:KEND)
  ZIN(0,KSTA:KEND)=ZIN(1,KSTA:KEND)
  ZIN(NFLEVG+1,KSTA:KEND)=0.0_JPRB
  CALL SIVDERI(ISPCOL,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PSPIN=ZIN,PSPOUT=ZST)

  ZCOEF=RD*SITR/RCVD
  ZCOEG=1.0_JPRB/(RD*SITRA)
  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZST(JLEV,JSP)=ZCOEF*(ZHELP(JLEV,JSP)-ZCOEG*ZST(JLEV,JSP))
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
    ENDDO
  ENDDO

  !*       2.8  Increment surface pressure.

!cdir nodep
  DO JSP=KSTA,KEND
    ZZSPSPG(JSP)=ZZSPSPG(JSP)-ZBDT*ZSP(JSP)
  ENDDO

  !*       2.9  Increment vorticity

  ! LIMPF=T not yet coded in ALADIN.

ENDIF

!     ------------------------------------------------------------------

!*       3.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
  IF (LIMPF.OR.LVERFLT) PSPVORG(1:NFLEVG,KSTA:KEND)=&
   & ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (         KSTA:KEND)=ZZSPSPG (         KSTA:KEND)
  PSPSPDG(1:NFLEVG,KSTA:KEND)=ZZSPSPDG(1:NFLEVG,KSTA:KEND)
  PSPSVDG(1:NFLEVG,KSTA:KEND)=ZZSPSVDG(1:NFLEVG,KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------

!*       4.    VERTICAL FILTER.
!              ----------------

! 2-del-eta filter:  eps*f_(i-1) +(1-2*eps)*f_i + eps*f_(i+1)
! on VOR and DIV for levs 1 to NLEVVF

IF (LLDOVERFLT) THEN

  PSPVORG(1,KSTA:KEND)=  ZZSPVORG(1,KSTA:KEND)&
   & +REPSVFVO*(ZZSPVORG(2,KSTA:KEND)-ZZSPVORG(1,KSTA:KEND))
  PSPDIVG(1,KSTA:KEND)=  ZZSPDIVG(1,KSTA:KEND)&
   & +REPSVFDI*(ZZSPDIVG(2,KSTA:KEND)-ZZSPDIVG(1,KSTA:KEND))
  DO JLEV=2,NLEVVF
    PSPVORG(JLEV,KSTA:KEND)=  ZZSPVORG(JLEV,KSTA:KEND)&
     & + REPSVFVO*(ZZSPVORG(JLEV-1,KSTA:KEND)&
     & -2.0_JPRB*ZZSPVORG(JLEV,KSTA:KEND) &
     & + ZZSPVORG(JLEV+1,KSTA:KEND))
    PSPDIVG(JLEV,KSTA:KEND)=  ZZSPDIVG(JLEV,KSTA:KEND)&
     & + REPSVFDI*(ZZSPDIVG(JLEV-1,KSTA:KEND)&
     & -2.0_JPRB*ZZSPDIVG(JLEV,KSTA:KEND) &
     & + ZZSPDIVG(JLEV+1,KSTA:KEND))
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSI_GEOGW',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNHSI_GEOGW
