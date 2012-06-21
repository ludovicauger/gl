SUBROUTINE ESPCHOR(CDCONF,KSTA,KEND,LDONEM,&
 & PSPVORG,PSPDIVG,PSPTG,PSPGFL,PSPSPG,&
 & PSPSPDG,PSPSVDG,PSPSNHXG)  

!**** *ESPCHOR* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN
!                 HORIZONTAL DIFFUSION

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!        horizontal diffusion

!**   Interface.
!     ----------
!        *CALL* *ESPCHOR(...)

!        Explicit arguments :  CDCONF    - configuration of work (see doc.)
!        --------------------  KSTA      - first column processed
!                              KEND      - last column processed
!                              LDONEM    - T if only one m if processed
!                              PSPVORG   - vorticity columns
!                              PSPDIVG   - divergence columns
!                              PSPTG     - temperature columns
!                              PSPGFL    - GFL
!                              PSPSPG    - surface pressure
!                              PSPSPDG   - nhs pressure departure col.
!                              PSPSVDG   - nhs vertical divergence col.
!                              PSPSNHXG  - nhs "X" divergence col.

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
!        Karim YESSAD (Feb 2005, moving the horiz. diffusion part in ESPCHOR)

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
USE YOMDYNA  , ONLY : NVDVAR   ,LSLHD_W  ,LSLHD_SVD,LGWADV
USE YOMVX    , ONLY : VMAXBELOW
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE  ,RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE   ,RDSDIVE ,RDSVDE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : NPME     ,MVALUE
USE YEMGEO   , ONLY : ELX      ,ELY
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    
USE YOMCT3   , ONLY : LSPC_FROM_DI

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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSNHXG(NFLEVG,KSTA:KEND) 

!     ------------------------------------------------------------------

!     ZCFL   : CFL CRITERION
REAL(KIND=JPRB) :: ZCFL
REAL(KIND=JPRB) :: ZVMAX

INTEGER(KIND=JPIM) :: IM, IN, IOFF, ISP, JLEV, JSP, JGFL
INTEGER(KIND=JPIM) :: ILEVG

REAL(KIND=JPRB) :: ZDT, ZFACFR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

! The use of nvalue must match the definition in suelap.F

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCHOR',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF

!     ------------------------------------------------------------------

!*           1.  Spectral "enhanced diffusion"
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
        IF (NVDVAR == 4 .AND. .NOT.LGWADV) THEN
!OCL NOVREC
          DO JSP=KSTA,KEND
            IM=MVALUE(JSP+IOFF)
            IN=NVALUE(JSP+IOFF)
            ZCFL=ABS(TDT*0.5_JPRB)*2.0_JPRB*RPI*&
             &SQRT((REAL(IN+2,JPRB)/(ELY))**2+(REAL(IM+2,JPRB)/(ELX))**2)*ZVMAX
            ZFACFR= 1.0_JPRB/(1.0_JPRB+RFREIN*MAX(0.0_JPRB,ZCFL-FLCCRI))
            PSPSNHXG(JLEV,JSP)=PSPSNHXG(JLEV,JSP)*ZFACFR
          ENDDO
        ENDIF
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

!*       2.    Horizontal diffusion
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
    IF (LSLHD_W.AND.LSPC_FROM_DI) THEN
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
      IF( NVDVAR == 4 .AND. .NOT.LGWADV)THEN
        DO JLEV=1,NFLEVG
          #ifdef SX4
!cdir nodep
          #endif
          PSPSNHXG(JLEV,JSP)= &
           & PSPSNHXG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP))
        ENDDO
      ENDIF
      IF (LSLHD_SVD.AND.LSPC_FROM_DI) THEN
      ! * Additional diffusion of VD done in the direct integration only.
        DO JLEV=1,NFLEVG
        #ifdef SX4
!cdir nodep
        #endif
          PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVDE(JLEV,ISP))
        ENDDO
      ENDIF
      IF (LSLHD_SVD.AND.NVDVAR==4.AND.LSPC_FROM_DI .AND. .NOT.LGWADV) THEN
        ! * Additional diffusion of aux VD done in the direct integration only.
        DO JLEV=1,NFLEVG
          #ifdef SX4
!cdir nodep
          #endif
          PSPSNHXG(JLEV,JSP)= &
           & PSPSNHXG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVDE(JLEV,ISP))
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

IF (LHOOK) CALL DR_HOOK('ESPCHOR',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCHOR
