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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,LSPT
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TDT      ,FLCCRI   ,RFREIN   ,LFREIN  
USE YOMVX    , ONLY : VMAX
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE ,RDIPDE   ,RDIVDE   ,RDISPE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : NPME     ,MVALUE
USE YEMGEO   , ONLY : ELX      ,ELY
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

!     ZCFL   : CFL CRITERION
!     ZCFLSV : CFL CRITERION DEVIDED BY (MAX WIND*MAP FACTOR)
REAL(KIND=JPRB) :: ZCFL(NFLEVG)

INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, JLEV, JSP, JGFL

REAL(KIND=JPRB) :: ZCFLSV, ZDT, ZFACFR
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

!*           1.  Spectral "enhanced diffusion"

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

IF (LHOOK) CALL DR_HOOK('ESPCHORAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCHORAD
