SUBROUTINE SPCSIAD(CDCONF,KM,KMLOC,KSTA,KEND,LDONEM,KSPEC2V,PSPVORG,&
 & PSPDIVG,PSPTG,PSPSPG)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL
USE YOMDYN   , ONLY : SCGMAP   ,SIMO     ,SIMI     ,SIVP     ,&
 & SIHEG    ,SIHEG2   ,TDT      ,BETADT   ,VESL     ,LSIDG    ,&
 & XIDT     ,LIMPF  
USE YOMLAP   , ONLY : NVALUE   ,NSE0L    ,RLAPDI   ,RLAPIN
USE YOMCST   , ONLY : ROMEGA
USE YOMGEM   , ONLY : RSTRET


!**** *SPCSIAD* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS - ADJOINT

!               Caution! Only works for a triangular truncation, i.e.
!                        NASRN(n)=n.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSIAD(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KMLOC   - Zonal wavenumber (DM-local numbering)
!                              KSTA    - First column processed
!                              KEND    - Number of columns processed
!                              LDONEM  - T if only one m if processed
!                              KSPEC2V - Wave dimensioning 
!                              PSPVORG - Vorticity columns
!                              PSPDIVG - Divergence columns
!                              PSPTG   - Temperature columns
!                              PSPSPG  - Surface Pressure

!     Method.
!     -------

!     Externals.
!     ----------
!        Calls SITNUAD,SIGAMAD,MXMAOP,MXTURE,MXTURS,MXPTMA.
!        Called by SPCMAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud, Jean-Noel Thepaut and Philippe Courtier (ECMWF)

!     Modifications.
!     --------------
!        Original : 87-11-24 (in the good old days spcsiad.F was part 
!                             of spcad.F)
!        Adjoint of the semi-implicit part: 89-12-12
!        K. YESSAD (03-1994): multitasking on zonal wave number.
!                             semi-implicit scheme with not reduced divergence.
!                             different coefficients for T and q diffusions.
!                             unified horizontal diffusions.
!                             CDCONF='I'.
!                             content of SPHDGAD put into SPCAD.
!        K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!        K. YESSAD (MARCH 1995):
!            - Real/imag parts stored in conventional order in work arrays
!              as it is already made in SPC.
!            - Use new array NSE0 (of YOMLAP) to define IS0.
!        L. Isaksen 95-06-06  Reordering of spectral arrays
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        L. Isaksen 96-05-05  NFLEV --> NFLEVG for consistency only
!        M.Tolstykh 96-10-14 Fourier space horizontal diffusion
!        L.Isaksen 96-12-12 Merged with message passing version.
!                           Renamed and recoded.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        C. Temperton 99-09-20: LIMPF option added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad 15-May-2006: memory optimisations for stretched geometry
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMLOC
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
LOGICAL           ,INTENT(IN)    :: LDONEM 
INTEGER(KIND=JPIM)               :: KSPEC2V ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPVORG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPDIVG(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPTG  (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPG (       KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIV  (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZHELP  (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST    (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP    (       KSTA:KEND)
REAL(KIND=JPRB) :: ZSDIVP (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSPDIVP(NFLEVG,KSTA:KEND)

REAL(KIND=JPRB) :: ZSDIVPL (NFLEVG,KM:NSMAX,2)
REAL(KIND=JPRB) :: ZSPDIVPL(NFLEVG,KM:NSMAX,2)

REAL(KIND=JPRB) :: ZALPHA(KM:NSMAX+1)
REAL(KIND=JPRB) :: ZDENIM(KM:NSMAX+1)
REAL(KIND=JPRB) :: ZEPSI(KM:NSMAX)
REAL(KIND=JPRB) :: ZFPLUS(KM-1:NSMAX+1)
REAL(KIND=JPRB) :: ZFMINUS(KM:NSMAX+2)

INTEGER(KIND=JPIM) :: II, ILO, IN, IOFF, IS0, IS02, ISE, ISPCOL, JLEV, JN, JSP,&
 & IMSP, IRSP, JL  

REAL(KIND=JPRB) :: ZAL, ZBDT, ZBDT2, ZEM, ZEN, ZF, ZTEMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "mxmaop.h"
END INTERFACE

#include "mxptma.intfb.h"
#include "mxture.intfb.h"
#include "mxturs.intfb.h"
#include "sigamad.intfb.h"
#include "simplico.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCSIAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(NCONF == 1&
   & .OR.NCONF == 131 &
   & .OR.NCONF == 302 &
   & .OR.NCONF == 401 &
   & .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)THEN  

  IF (LDONEM) THEN
    IOFF=NPTRSVF(MYSETV)-1
  ELSE
    IOFF=NPTRSV(MYSETV)-1
  ENDIF
  ISPCOL=KEND-KSTA+1

!       To avoid interface blocks we copy data to local arrays

  IF (LIMPF) ZZSPVORG(1:NFLEVG,KSTA:KEND)=PSPVORG(1:NFLEVG,KSTA:KEND)
  ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
  ZZSPTG  (1:NFLEVG,KSTA:KEND)=PSPTG  (1:NFLEVG,KSTA:KEND)
  ZZSPSPG (  KSTA:KEND)=PSPSPG (  KSTA:KEND)

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

!*       1.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        1.1  Preliminary initialisations.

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

    ZHELP(:,:)=0.0_JPRB
    ZST(:,:)=0.0_JPRB
    ZSP(:)=0.0_JPRB

!            Set up helper arrays for implicit Coriolis case

    IF (LIMPF) THEN
      ZEM=REAL(KM,JPRB)
      ZAL=2.0_JPRB*ZBDT*ROMEGA*ZEM
      ILO=KM
      IF (KM == 0) THEN
        ZALPHA(0)=0.0_JPRB
        ZDENIM(0)=0.0_JPRB
        ZEPSI(0)=0.0_JPRB
        ILO=1
      ENDIF
      DO JL=ILO,NSMAX
        ZEN=REAL(JL,JPRB)
! !!! N.B. ZALPHA is set up with the negative of the value used in
!     SPCSI, in order to simplify the manipulations with complex numbers
        ZALPHA(JL)=-ZAL/(ZEN*(ZEN+1.0_JPRB))
        ZDENIM(JL)=1.0_JPRB/(1.0_JPRB+ZALPHA(JL)**2)
        ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-1.0_JPRB))
      ENDDO
      ZALPHA(NSMAX+1)=0.0_JPRB
      ZDENIM(NSMAX+1)=0.0_JPRB

      IF (KM == 0) THEN
        ZFPLUS(0)=0.0_JPRB
        ZFMINUS(0)=0.0_JPRB
      ENDIF
      ZF=2.0_JPRB*ZBDT*ROMEGA
      DO JL=ILO,NSMAX-1
        ZEN=REAL(JL,JPRB)
        ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0_JPRB)
        ZFMINUS(JL)=ZF*(ZEN+1.0_JPRB)*ZEPSI(JL)/ZEN
      ENDDO
      ZEN=REAL(NSMAX,JPRB)
      ZFPLUS(NSMAX)=0.0_JPRB
      ZFMINUS(NSMAX)=ZF*(ZEN+1.0_JPRB)*ZEPSI(NSMAX)/ZEN
      ZFPLUS(NSMAX+1)=0.0_JPRB
      ZFMINUS(NSMAX+1)=0.0_JPRB
      ZFMINUS(NSMAX+2)=0.0_JPRB
    ENDIF

!*       1.5  Increment vorticity

    IF (LIMPF) THEN
      IF (KM == 0) THEN
        DO JN=2,NSMAX
          DO JLEV=1,NFLEVG
            IRSP=KSTA+(JN-KM)*2
            ZZSPDIVG(JLEV,IRSP-2)=ZZSPDIVG(JLEV,IRSP-2)&
             & -ZDENIM(JN)*ZFMINUS(JN)*ZZSPVORG(JLEV,IRSP)  
          ENDDO
        ENDDO
        DO JN=1,NSMAX-1
          DO JLEV=1,NFLEVG
            IRSP=KSTA+(JN-KM)*2
            ZZSPDIVG(JLEV,IRSP+2)=ZZSPDIVG(JLEV,IRSP+2)&
             & -ZDENIM(JN)*ZFPLUS(JN)*ZZSPVORG(JLEV,IRSP)  
          ENDDO
        ENDDO
      ELSE
        DO JN=KM+1,NSMAX
          DO JLEV=1,NFLEVG
            IRSP=KSTA+(JN-KM)*2
            IMSP=IRSP+1
            ZZSPDIVG(JLEV,IRSP-2)=ZZSPDIVG(JLEV,IRSP-2)&
             & -ZDENIM(JN)*ZFMINUS(JN)*(ZZSPVORG(JLEV,IRSP)&
             & -ZALPHA(JN)*ZZSPVORG(JLEV,IMSP))  
            ZZSPDIVG(JLEV,IMSP-2)=ZZSPDIVG(JLEV,IMSP-2)&
             & -ZDENIM(JN)*ZFMINUS(JN)*(ZZSPVORG(JLEV,IMSP)&
             & +ZALPHA(JN)*ZZSPVORG(JLEV,IRSP))  
          ENDDO
        ENDDO
        DO JN=KM,NSMAX-1
          DO JLEV=1,NFLEVG
            IRSP=KSTA+(JN-KM)*2
            IMSP=IRSP+1
            ZZSPDIVG(JLEV,IRSP+2)=ZZSPDIVG(JLEV,IRSP+2)&
             & -ZDENIM(JN)*ZFPLUS(JN)*(ZZSPVORG(JLEV,IRSP)&
             & -ZALPHA(JN)*ZZSPVORG(JLEV,IMSP))  
            ZZSPDIVG(JLEV,IMSP+2)=ZZSPDIVG(JLEV,IMSP+2)&
             & -ZDENIM(JN)*ZFPLUS(JN)*(ZZSPVORG(JLEV,IMSP)&
             & +ZALPHA(JN)*ZZSPVORG(JLEV,IRSP))  
          ENDDO
        ENDDO
      ENDIF
    ENDIF

!*       1.4  Increment Temperature and surface pressure

    DO JSP=KSTA,KEND
      ZSP(JSP)=ZSP(JSP)-ZBDT*ZZSPSPG(JSP)
    ENDDO
    DO JSP=KSTA,KEND
      DO JLEV=1,NFLEVG
        ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*ZZSPTG(JLEV,JSP)
      ENDDO
    ENDDO

!*       1.3  Solve Helmholtz equation

!        If LSIDG, adjoint of following operation:
!          (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
!                                  and [  nu * (GM**2 * DIVprim(t+dt)) ]
!        or if not LSIDG, adjoint of following operation:
!          (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
!                                     and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]
    CALL SITNUAD(1,NFLEVG,ZHELP,ZST,ZSP,ISPCOL)
    IF (LSIDG) THEN

      ZSPDIVPL(:,:,:)=0.0_JPRB
      ZSDIVPL(:,:,:)=0.0_JPRB

      DO JN=KM,NSMAX
        ISE=KSTA+2*(JN-KM)
        ZSPDIVPL(:,JN,1:2)=ZHELP(:,ISE:ISE+1)
      ENDDO

      IS0=NSE0L(KMLOC)
      IS02=0
      II=MIN(KM,1)+1

!           Adjoint of:
!           ZSPDIV=(DIVprim(t+dt)) --> ZHELP=(GM**2 * DIVprim(t+dt)) .
      CALL MXPTMA(NSMAX+1-KM,NFLEVG,NFLEVG,II,SCGMAP(IS0+1,1),&
       & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
       & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
       & ZSPDIVPL,ZSDIVPL)  

      DO JN=KM,NSMAX
        ISE=KSTA+2*(JN-KM)
        ZHELP(:,ISE:ISE+1)=ZSDIVPL(:,JN,1:2)
      ENDDO

      DO JSP=KSTA,KEND
        DO JLEV=1,NFLEVG
          ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)
        ENDDO
      ENDDO

    ELSE

!           Adjoint of:
!        ZSPDIV=(DIVprim(t+dt)) --> ZPSPDIVG=(GMBAR**2 * DIVprim(t+dt)).

      DO JSP=KSTA,KEND
        DO JLEV=1,NFLEVG
          ZZSPDIVG(JLEV,JSP)=ZZSPDIVG(JLEV,JSP)+ZHELP(JLEV,JSP)*RSTRET*RSTRET
        ENDDO
      ENDDO
    ENDIF

!         Vertical eigenmodes space --> current space.

    CALL MXMAOP(SIMO,NFLEVG,1,ZZSPDIVG,1,NFLEVG,ZSPDIVP,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)  

    IF (LSIDG) THEN

!             Adjoint of: inversion of two tridiagonal systems
!                (Helmholtz equation) --> (SIMI*DIVprim(t+dt)).

      DO JN=KM,NSMAX
        ISE=KSTA+2*(JN-KM)
        ZSPDIVPL(:,JN,1:2)=ZSPDIVP(:,ISE:ISE+1)
      ENDDO

      IF (KM > 0) THEN
!             Inversion of a symmetric matrix: we keep the same
!              LU decomposition as in SPC.
        CALL MXTURS(NSMAX+1-KM,NFLEVG,NFLEVG,II,&
         & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
         & ZSPDIVPL,ZSDIVPL)  
      ELSEIF (KM == 0) THEN
!             Inversion of a non symmetric matrix: the decomposition
!              LU in the direct code gives here a decomposition
!              transp(U)*transp(L).
        CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,-3,.TRUE.,&
         & SIHEG(1,IS0+1,1),SIHEG2(1,IS02+1,2),&
         & SIHEG2(1,IS02+1,3),ZSPDIVPL,ZSDIVPL)  
        CALL MXTURE(NSMAX+1-KM,NFLEVG,NFLEVG,II,2,.FALSE.,&
         & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3),&
         & ZSPDIVPL,ZSDIVPL)  
      ENDIF

      DO JN=KM,NSMAX
        ISE=KSTA+2*(JN-KM)
        ZSDIVP(:,ISE:ISE+1)=ZSDIVPL(:,JN,1:2)
      ENDDO

    ELSEIF (LIMPF) THEN

!               Solve complex pentadiagonal system

      CALL SIMPLICO(KM,NSMAX,NFLEVG,NFLEVG,ZALPHA(KM),&
       & ZDENIM(KM),ZFMINUS(KM+1),ZFPLUS(KM-1),SIVP,RLAPDI(0),&
       & ZBDT2,ZSPDIVP,ZSDIVP)  

    ELSE

!           Inversion of a diagonal system (Helmholtz equation)
!            --> (SIMI*DIVprim(t+dt)).

      DO JSP=KSTA,KEND
        DO JLEV=1,NFLEVG
          ZSDIVP(JLEV,JSP)=ZSPDIVP(JLEV,JSP)&
           & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*RLAPDI(NVALUE(JSP+IOFF)))  
        ENDDO
      ENDDO
    ENDIF

!         Current space --> vertical eigenmodes space.

    CALL MXMAOP(SIMI,NFLEVG,1,ZSDIVP,1,NFLEVG,ZSDIV,1,NFLEVG,&
     & NFLEVG,NFLEVG,ISPCOL)  

!*      2.2  Computes right-hand side of Helmholtz equation.

    IF (LIMPF) THEN

!        Add [F] * result to rhs of Helmholtz equation

      DO JN=KM+1,NSMAX
        DO JLEV=1,NFLEVG
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZZSPVORG(JLEV,IRSP-2)=ZZSPVORG(JLEV,IRSP-2)&
           & + ZFMINUS(JN)*ZSDIV(JLEV,IRSP)  
          ZZSPVORG(JLEV,IMSP-2)=ZZSPVORG(JLEV,IMSP-2)&
           & + ZFMINUS(JN)*ZSDIV(JLEV,IMSP)  
        ENDDO
      ENDDO

      DO JN=KM,NSMAX-1
        DO JLEV=1,NFLEVG
          IRSP=KSTA+(JN-KM)*2
          IMSP=IRSP+1
          ZZSPVORG(JLEV,IRSP+2)=ZZSPVORG(JLEV,IRSP+2)&
           & + ZFPLUS(JN)*ZSDIV(JLEV,IRSP)  
          ZZSPVORG(JLEV,IMSP+2)=ZZSPVORG(JLEV,IMSP+2)&
           & + ZFPLUS(JN)*ZSDIV(JLEV,IMSP)  
        ENDDO
      ENDDO

!        Multiply rhs of vorticity equation by INV[J*]

      IF (KM > 0) THEN
        DO JN=KM,NSMAX
          DO JLEV=1,NFLEVG
            IRSP=KSTA+(JN-KM)*2
            IMSP=IRSP+1
            ZTEMP=ZDENIM(JN)*(ZZSPVORG(JLEV,IMSP)&
             & +ZALPHA(JN)*ZZSPVORG(JLEV,IRSP))  
            ZZSPVORG(JLEV,IRSP)=ZDENIM(JN)*(ZZSPVORG(JLEV,IRSP)&
             & -ZALPHA(JN)*ZZSPVORG(JLEV,IMSP))  
            ZZSPVORG(JLEV,IMSP)=ZTEMP
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    IF (LSIDG) THEN
      IF (KM > 0) THEN
        DO JSP=KSTA,KEND
          DO JLEV=1,NFLEVG
            IN=NVALUE(JSP+IOFF)
            ZZSPDIVG(JLEV,JSP)=RLAPIN(IN)*ZSDIV(JLEV,JSP)
            ZSDIV(JLEV,JSP)=-ZBDT*ZSDIV(JLEV,JSP)
          ENDDO
        ENDDO
      ELSE
        DO JSP=KSTA,KEND
          DO JLEV=1,NFLEVG
            IN=NVALUE(JSP+IOFF)
            ZZSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
            ZSDIV(JLEV,JSP)=-ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
          ENDDO
        ENDDO
      ENDIF
    ELSE
      DO JSP=KSTA,KEND
        DO JLEV=1,NFLEVG
          IN=NVALUE(JSP+IOFF)
          ZZSPDIVG(JLEV,JSP)=ZSDIV(JLEV,JSP)
          ZSDIV(JLEV,JSP)=-ZBDT*RLAPDI(IN)*ZSDIV(JLEV,JSP)
        ENDDO
      ENDDO
    ENDIF

    CALL SIGAMAD(1,NFLEVG,ZSDIV,ZZSPTG,ZZSPSPG,ISPCOL)

  ENDIF

  IF (LIMPF) PSPVORG(1:NFLEVG,KSTA:KEND)=ZZSPVORG(1:NFLEVG,KSTA:KEND)
  PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTG  (1:NFLEVG,KSTA:KEND)=ZZSPTG  (1:NFLEVG,KSTA:KEND)
  PSPSPG (  KSTA:KEND)=ZZSPSPG (  KSTA:KEND)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPCSIAD
