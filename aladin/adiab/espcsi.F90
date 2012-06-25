SUBROUTINE ESPCSI(&
 ! --- INPUT -----------------------------------------------------------------
 & CDCONF,KM,KMLOC,KSTA,KEND,LDONEM,&
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG,&
 & PSPTNDSI_VORG,PSPTNDSI_DIVG,PSPTNDSI_TG)  

!**** *ESPCSI* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN
!                 SEMI-IMPLICIT SCHEME (HYDROSTATIC MODEL)

! !! The structure of ESPCSI must remain very close to SPCSI !!
!    The only differences between ESPCSI and SPCSI are the following ones:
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
!        semi-implicit correction for hydrostatic model

!**   Interface.
!     ----------
!        *CALL* *ESPCSI(...)

!        Explicit arguments :
!        --------------------
!         INPUT:
!          CDCONF    - configuration of work (see doc.)
!          KM        - Zonal wavenumber
!          KMLOC   - Zonal wavenumber (DM-local numbering)
!          KSTA      - first column processed
!          KEND      - last column processed
!          LDONEM    - T if only one m if processed

!         INOUT:
!          PSPVORG   - Vorticity columns
!          PSPDIVG   - divergence columns
!          PSPTG     - temperature columns
!          PSPSPG    - surface pressure
!          PSPTNDSI_VORG -vorticity   SI tendencies
!          PSPTNDSI_DIVG -Divergence  SI tendencies
!          PSPTNDSI_TG -Temperature SI tendencies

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
!        Sylvie Malardel (original, March 1992)
!        Karim YESSAD (Feb 2005, moving the hydrostatic SI part in ESPCSI)

!     Modifications.
!     --------------
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!        A. Bogatchev: (Jun 2008). Phasing cy34
!        F. Vana and NEC: (September 2008) - optimization 
!        K. Yessad (Aug 2009): remove LSITRIC option.
!        I. Santos, I. Martinez (Mar 2010): Variable map factor for RTM.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YEMDIM   , ONLY : NISNAX
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL
USE YOMDYN   , ONLY : SIMO     ,SIMI     ,&
 & SIVP     ,SIHEG    ,SIHEG2   ,&
 & TDT      ,BETADT   ,VESL     ,&
 & XIDT     ,LIMPF    ,LVERFLT  ,REPSVFVO ,REPSVFDI ,&
 & NLEVVF
USE YEMDYN   , ONLY : LESIDG  ,ESCGMAP
USE YOMLAP   , ONLY : NVALUE  ,NSE0L 
USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM   ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YOMLDDH   , ONLY : LRDDHDYN, LOPTSIDH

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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDSI_VORG(:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDSI_DIVG(:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDSI_TG(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPVORG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPDIVG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPTG  (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPG (       KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZHELP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(NFLEVG,KSTA:KEND)

REAL(KIND=JPRB), ALLOCATABLE :: ZSDIVPL (:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPDIVPL(:,:,:)

REAL(KIND=JPRB) :: ZPD(0:NSMAX), ZPE(0:NSMAX), ZPF(0:NSMAX)

INTEGER(KIND=JPIM) :: II, IM, IN, IOFF, ISP, IS0, IS02, ISE,&
 & ISPCOL, JLEV, JSP, JN

REAL(KIND=JPRB) :: ZBDT, ZBDT2, ZCT

LOGICAL :: LL3D,LLDOSI,LLDOVERFLT,LLDDHSI,LLOPTDDH

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "mxmaop.h"
END INTERFACE

#include "mxptma.h"
#include "mxture.h"
#include "mxturs.h"

#include "abor1.intfb.h"
#include "sigam.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LL3D=(NCONF == 1.OR.NCONF == 131.OR.NCONF == 401 &
 & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)
LLDOSI=LL3D.AND.(CDCONF == 'A'.OR.CDCONF == 'I'.OR.&
 & CDCONF == 'S' .OR. CDCONF == 'T')
LLDOVERFLT=LL3D.AND.LVERFLT.AND.CDCONF == 'A'
LLDDHSI=LL3D.AND.LRDDHDYN
LLOPTDDH=LLDDHSI.AND.LOPTSIDH

! LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).

IF (LIMPF) CALL ABOR1(' ESPCSI: LIMPF=T not yet available in ALADIN')

!     ------------------------------------------------------------------

!*       1.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
!$OMP PARALLEL DO PRIVATE(JLEV)
  DO JLEV=1,NFLEVG
    IF (LIMPF.OR.LVERFLT) ZZSPVORG(JLEV,KSTA:KEND)=&
     & PSPVORG(JLEV,KSTA:KEND)
    ZZSPDIVG(JLEV,KSTA:KEND)=PSPDIVG(JLEV,KSTA:KEND)
    ZZSPTG  (JLEV,KSTA:KEND)=PSPTG  (JLEV,KSTA:KEND)
  ENDDO
!$OMP END PARALLEL DO
    ZZSPSPG (     KSTA:KEND)=PSPSPG (     KSTA:KEND)
ENDIF
IF (LLOPTDDH) THEN
  IF (LIMPF.OR.LVERFLT) PSPTNDSI_VORG(1:NFLEVG,KSTA:KEND)=&
    & - PSPVORG(1:NFLEVG,KSTA:KEND)
  PSPTNDSI_DIVG(1:NFLEVG,KSTA:KEND)=-PSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTNDSI_TG  (1:NFLEVG,KSTA:KEND)=-PSPTG  (1:NFLEVG,KSTA:KEND)
  !the case of surface pressure has not been treated yet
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

  IF (LESIDG) THEN
    ALLOCATE(ZSDIVPL(NFLEVG,0:NISNAX(KM),4))
    ALLOCATE(ZSPDIVPL(NFLEVG,0:NISNAX(KM),4))
    DO JN=0,NSMAX
      ZPD(JN)=ESCGMAP(1) 
      ZPE(JN)=ESCGMAP(2)
      ZPF(JN)=ESCGMAP(3)
    ENDDO
  ENDIF

  !*        2.2  Set up helper arrays for implicit Coriolis case.

  ! LIMPF=T not yet coded in ALADIN.

  !*        2.3  Computes right-hand side of Helmholtz equation.

  CALL SIGAM(1,NFLEVG,ZSDIV,ZZSPTG,ZZSPSPG,ISPCOL)

  IF (LESIDG) THEN
    !  km such as "n always >0": zsdiv=rlepinm*zzspdivg-zbdt*zsdiv
    !  km such as "n can be 0": zsdiv=zzspdivg-zbdt*rlepdim*zsdiv
    IF (KM > 0) THEN
      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSDIV(JLEV,JSP)=RLEPINM(ISP)*ZZSPDIVG(JLEV,JSP)&
           & -ZBDT*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO 
    ELSE
      DO JLEV=1,NFLEVG
        DO JSP=KSTA,KEND
          IN=NVALUE(JSP+IOFF)
          IM=MVALUE(JSP+IOFF)
          ISP=NPME(IM)+IN
          ZSDIV(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)&
           & -ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO
    ENDIF

  ELSE

!cdir noloopchg
!$OMP PARALLEL DO PRIVATE(JLEV,JSP,IN,IM,ISP)
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        IN=NVALUE(JSP+IOFF)
        IM=MVALUE(JSP+IOFF)
        ISP=NPME(IM)+IN
        ZSDIV(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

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
    ZSDIVPL(:,:,:)=0.0_JPRB
    ZSPDIVPL(:,:,:)=0.0_JPRB

    DO JN=0,NISNAX(KM)
      ISE=KSTA+4*JN
      ZSDIVPL(:,JN,1:4)=ZSDIVP(:,ISE:ISE+3)
    ENDDO

    IF (KM > 0) THEN

      !               Inversion of a symmetric matrix.
      II = 4
      CALL MXTURS(NISNAX(KM)+1,NFLEVG,NFLEVG,II,&
       & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
       & ZSDIVPL,ZSPDIVPL)
    ELSE

      !               Inversion of a non-symmetric matrix.
      II = 2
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

!cdir noloopchg
!$OMP PARALLEL DO PRIVATE(JLEV,JSP,IN,IM,ISP)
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
!$OMP END PARALLEL DO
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
     & ZPD,ZPE,ZPF,ZPE,ZPF,&
     & ZSDIVPL,ZSPDIVPL)

    !           Reorganisation of ZSPDIVPL

    DO JN=0,NISNAX(KM)
      ISE=KSTA+4*JN
      ZHELP(:,ISE:ISE+3)=ZSPDIVPL(:,JN,1:4)
    ENDDO

  ELSE

    !       ZZSPDIVG=(DIVprim(t+dt)) --> ZHELP=(GMBAR**2 * DIVprim(t+dt)) .
    !       where GMBAR=max(M)

!cdir noloopchg
!$OMP PARALLEL DO PRIVATE(JLEV,JSP)
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JSP=KSTA,KEND
        ZHELP(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)*RSTRET*RSTRET
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

  ENDIF

  !       If LESIDG:
  !         (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
  !                                 and [  nu * (GM**2 * DIVprim(t+dt)) ]
  !       or if not LESIDG:
  !         (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
  !                                    and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]
  !         where GMBAR=max(M)
 
  CALL SITNU(1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)

  !*       2.5  Increment Temperature and surface pressure
    
!cdir noloopchg
!$OMP PARALLEL DO PRIVATE(JLEV,JSP)
  DO JLEV=1,NFLEVG
!cdir nodep
    DO JSP=KSTA,KEND
      ZZSPTG(JLEV,JSP)=ZZSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
!cdir nodep
  DO JSP=KSTA,KEND
    ZZSPSPG(JSP)=ZZSPSPG(JSP)-ZBDT*ZSP(JSP)
  ENDDO

  !*       2.6  Increment vorticity

  ! LIMPF=T not yet coded in ALADIN.

  ! Deallocations
  IF (LESIDG) THEN
    DEALLOCATE(ZSDIVPL)
    DEALLOCATE(ZSPDIVPL)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    MEMORY TRANSFER.
!              ----------------

IF (LL3D) THEN
!$OMP PARALLEL DO PRIVATE(JLEV)
  DO JLEV = 1, NFLEVG
    IF (LIMPF.OR.LVERFLT) PSPVORG(JLEV,KSTA:KEND)=&
     & ZZSPVORG(JLEV,KSTA:KEND)
    PSPDIVG(JLEV,KSTA:KEND)=ZZSPDIVG(JLEV,KSTA:KEND)
    PSPTG  (JLEV,KSTA:KEND)=ZZSPTG  (JLEV,KSTA:KEND)
  ENDDO
!$OMP END PARALLEL DO
  PSPSPG (     KSTA:KEND)=ZZSPSPG (     KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------
    
!*       4.    MEMORY TRANSFER FOR DDH SI.
!              ----------------
  

IF (LLDDHSI) THEN
  IF (LIMPF.OR.LVERFLT) PSPTNDSI_VORG(1:NFLEVG,KSTA:KEND)=&
   & PSPTNDSI_VORG(1:NFLEVG,KSTA:KEND) + PSPVORG(1:NFLEVG,KSTA:KEND)
  PSPTNDSI_DIVG(1:NFLEVG,KSTA:KEND)=PSPTNDSI_DIVG(1:NFLEVG,KSTA:KEND)&
   & + PSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTNDSI_TG(1:NFLEVG,KSTA:KEND)=PSPTNDSI_TG(1:NFLEVG,KSTA:KEND)&
   & + PSPTG(1:NFLEVG,KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------

!*       5.    VERTICAL FILTER.
!              ----------------

! 2-del-eta filter:  eps*f_(i-1) +(1-2*eps)*f_i + eps*f_(i+1)
! on VOR and DIV for levs 1 to NLEVVF

IF (LLDOVERFLT) THEN
  ZCT=TDT/(1._JPRB+TDT)
  PSPVORG(1,KSTA:KEND)=  ZZSPVORG(1,KSTA:KEND)&
   & +ZCT*REPSVFVO*(ZZSPVORG(2,KSTA:KEND)-ZZSPVORG(1,KSTA:KEND))
  PSPDIVG(1,KSTA:KEND)=  ZZSPDIVG(1,KSTA:KEND)&
   & +ZCT*REPSVFDI*(ZZSPDIVG(2,KSTA:KEND)-ZZSPDIVG(1,KSTA:KEND))
!cdir noloopchg
  DO JLEV=2,NLEVVF
    PSPVORG(JLEV,KSTA:KEND)=  ZZSPVORG(JLEV,KSTA:KEND)&
     & + ZCT*REPSVFVO*(ZZSPVORG(JLEV-1,KSTA:KEND)&
     & -2.0_JPRB*ZZSPVORG(JLEV,KSTA:KEND) &
     & + ZZSPVORG(JLEV+1,KSTA:KEND))
    PSPDIVG(JLEV,KSTA:KEND)=  ZZSPDIVG(JLEV,KSTA:KEND)&
     & + ZCT*REPSVFDI*(ZZSPDIVG(JLEV-1,KSTA:KEND)&
     & -2.0_JPRB*ZZSPDIVG(JLEV,KSTA:KEND) &
     & + ZZSPDIVG(JLEV+1,KSTA:KEND))
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSI',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCSI
