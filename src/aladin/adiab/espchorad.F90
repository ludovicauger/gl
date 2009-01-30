SUBROUTINE ESPCHORAD(CDCONF,KSTA,KEND,LDONEM,&
 & PSPVORG,PSPDIVG,PSPTG,PSPGFL,PSPSPG,&
 & PSPSPDG,PSPSVDG)  

!**** *ESPCHORAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT
!                   HORIZONTAL DIFFUSION 

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!        horizontal diffusion

!**   Interface.
!     ----------
!        *CALL* *ESPCHORAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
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
!        Andras Horanyi (original, July 1995)
!        Karim YESSAD (Feb 2005, moving the horiz. diffusion part in ESPCHORAD)

!     Modifications.
!     --------------
!   K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!   F. Vanna 13-Jan-2009: supported diffusion if LSLHD
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,LSPT
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYNA  , ONLY : LSLHD_STATIC ,LSLHD_W
USE YOMDYN   , ONLY : RCORDIT  ,TDT
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDSVORE ,RDSDIVE ,RDITE    ,&
 & RDIGFLE ,RDIPDE   ,RDIVDE   ,RDISPE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : NPME     ,MVALUE
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDONEM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVORG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, JLEV, JSP, JGFL

REAL(KIND=JPRB) :: ZDT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! The use of nvalue must match the definition in suelap.F

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCHORAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF

!     ------------------------------------------------------------------

!*       2.    Horizontal diffusion
!              --------------------

IF (CDCONF == 'A') THEN

  ZDT=ABS(TDT)
  CALL GSTATS(1035,0)

!$OMP PARALLEL&
!$OMP& PRIVATE(JSP,JLEV,IN,IM,JGFL,ISP)
  ! * Log(prehyds):
!cdir nodep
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
    IF (LSLHD_W.AND.(.NOT.LSLHD_STATIC)) THEN
      ! * Additional diffusion
      DO JLEV=1,NFLEVG
!cdir nodep
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVORE(JLEV,ISP))
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSDIVE(JLEV,ISP))
      ENDDO
    ENDIF
    DO JLEV=1,NFLEVG
!cdir nodep
      PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVORE(JLEV,ISP))
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIDIVE(JLEV,ISP))
    ENDDO

    ! * Temperature:
    IF (LSPT) THEN
      DO JLEV=1,NFLEVG
!cdir nodep
        PSPSPG (JSP)=PSPSPG (JSP) +&
         & RCORDIT(JLEV)*PSPTG(JLEV,JSP)*ZDT*RDITE(JLEV,ISP)&
         & /(1.0_JPRB+ZDT*RDITE(JLEV,ISP))  
        PSPTG  (JLEV,JSP)=PSPTG  (JLEV,JSP)/(1.0_JPRB+ZDT*RDITE(JLEV,ISP))
      ENDDO
    ENDIF

    ! * NH variables:
    IF (LNHDYN) THEN
      DO JLEV=1,NFLEVG
!cdir nodep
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

IF (LHOOK) CALL DR_HOOK('ESPCHORAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCHORAD
