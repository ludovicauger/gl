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
!        Modified : 07-10-03 R. Radu optional spectral nudging 
!        Modified : 07-12-18 M. Deque isotropic spectral nudging
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,LSPT     ,NS3D     ,NFD2D    ,NFLEVL   ,&
 & NDGLG    ,NDLON
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,FLCCRI   ,RFREIN   ,LFREIN  
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_SVD,LNHX
USE YOMVX    , ONLY : VMAXBELOW
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE  ,RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE   ,RDSDIVE ,RDSVDE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : NPME     ,MVALUE
USE YEMGEO   , ONLY : ELX      ,ELY
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       ,YQ_NL
USE YOMCT3   , ONLY : LSPC_FROM_DI ,NSTEP
USE YEMCT0   , ONLY : LESPCPL
USE YEMCT3   , ONLY : LESWLS   ,EWB1     ,EWB2
USE YEMSPCPL , ONLY : NEDLSTSP ,GT3SPBUF ,NEFRSPCPL ,NEK0 ,NEK1,&
            &NEN1,NEN2,SPNUDVOR,SPNUDDIV ,SPNUDT   ,SPNUDQ  ,SPNUDSP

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
INTEGER(KIND=JPIM) :: I3SIZE, ISTART,  ISWAP1, ISWAP2, IGT3
INTEGER(KIND=JPIM) :: IFIELDS 

REAL(KIND=JPRB) ::  ZSPVOR(NFLEVL,KEND)
REAL(KIND=JPRB) ::  ZSPDIV(NFLEVL,KEND)
REAL(KIND=JPRB) ::  ZSPT(NFLEVL,KEND)
REAL(KIND=JPRB) ::  ZSPQ(NFLEVL,KEND)
REAL(KIND=JPRB) ::  ZSPSP(KEND)

INTEGER(KIND=JPIM) :: ILEVG

REAL(KIND=JPRB) :: ZINC, ZWB1, ZWB2, ZAL, ZD, ZALN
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
        IF (LNHX) THEN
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

!*       1.1   Spectral Coupling
!              --------------------

!IF (CDCONF == 'A' .AND. LESPCPL.AND.(MOD(NSTEP,NEFRSPCPL) == 0)) THEN
IF (LESPCPL.AND.(MOD(NSTEP,NEFRSPCPL) == 0)) THEN
   
  IFIELDS=NS3D*NFLEVL+NFD2D
  I3SIZE=NEDLSTSP*IFIELDS
  ISTART=0
  
  IF (LESWLS) THEN
    ISWAP1=ISTART+I3SIZE
    ISWAP2=ISTART
  ELSE
    ISWAP1=ISTART
    ISWAP2=ISTART+I3SIZE
  ENDIF

  IF (TSTEP > 0.0_JPRB) THEN
    ZINC=1.0_JPRB/REAL(NEFRSPCPL,JPRB)
  ELSE
    ZINC=-1.0_JPRB/REAL(NEFRSPCPL,JPRB)
  ENDIF
  ZWB1=EWB1-ZINC
  ZWB2=EWB2+ZINC

  IGT3=0

  ! Vorticity
  DO JLEV=1,NFLEVL
    DO JSP=KSTA,KEND   
      ZSPVOR(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3+JSP)+&
       &ZWB2*GT3SPBUF(ISWAP2+IGT3+JSP)
    ENDDO
    IGT3=IGT3+KEND

    ZALN=SPNUDVOR*MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(NEN2-JLEV,JPRB)/REAL(NEN2-NEN1,JPRB)) )
    DO JSP=KSTA,KEND
      IM=MVALUE(JSP+IOFF)
      IN=NVALUE(JSP+IOFF)
    ! NEK0 and NEK1 are assumed to concern x-direction
      ZD=REAL(IM**2,JPRB)+(REAL(IN*NDLON,JPRB)/REAL(NDGLG,JPRB))**2
      ZALN=ZALN*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD)/&
        &REAL(NEK1**2-NEK0**2,JPRB)) )
      ZAL=ZALN/(1.0_JPRB+ZALN)
      
      PSPVORG(JLEV,JSP)=(1.0_JPRB-ZAL)*PSPVORG(JLEV,JSP) +&
       &ZAL*ZSPVOR(JLEV,JSP)
    ENDDO
  ENDDO

  ! Divergence
  DO JLEV=1,NFLEVL
    DO JSP=KSTA,KEND   
      ZSPDIV(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3+JSP)+& 
       &ZWB2*GT3SPBUF(ISWAP2+IGT3+JSP)
    ENDDO
    IGT3=IGT3+KEND

    ZALN=SPNUDDIV*MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(NEN2-JLEV,JPRB)/REAL(NEN2-NEN1,JPRB)) )
    DO JSP=KSTA,KEND
      IM=MVALUE(JSP+IOFF)
      IN=NVALUE(JSP+IOFF)
      ZD=REAL(IM**2,JPRB)+(REAL(IN*NDLON,JPRB)/REAL(NDGLG,JPRB))**2
      ZALN=ZALN*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD)/&
        &REAL(NEK1**2-NEK0**2,JPRB)) )
      ZAL=ZALN/(1.0_JPRB+ZALN)
      
      PSPDIVG(JLEV,JSP)=(1.0_JPRB-ZAL)*PSPDIVG(JLEV,JSP) +&
       &ZAL*ZSPDIV(JLEV,JSP)
    ENDDO
  ENDDO
 
  ! Temperature
  DO JLEV=1,NFLEVL
    DO JSP=KSTA,KEND   
      ZSPT (JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3+JSP)+&
       &ZWB2*GT3SPBUF(ISWAP2+IGT3+JSP)
    ENDDO
    IGT3=IGT3+KEND

    ZALN=SPNUDT*MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(NEN2-JLEV,JPRB)/REAL(NEN2-NEN1,JPRB)) )
    DO JSP=KSTA,KEND
      IM=MVALUE(JSP+IOFF)
      IN=NVALUE(JSP+IOFF)
      ZD=REAL(IM**2,JPRB)+(REAL(IN*NDLON,JPRB)/REAL(NDGLG,JPRB))**2
      ZALN=ZALN*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD)/&
        &REAL(NEK1**2-NEK0**2,JPRB)) )
      ZAL=ZALN/(1.0_JPRB+ZALN)
      
      PSPTG(JLEV,JSP)=(1.0_JPRB-ZAL)*PSPTG(JLEV,JSP) +&
       &ZAL*ZSPT(JLEV,JSP)
    ENDDO
  ENDDO

  ! Specific Humidity
  IF (YQ_NL%LSP) THEN
    DO JLEV=1, NFLEVL
      DO JSP=KSTA,KEND   
        ZSPQ (JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3+JSP)+&
         &ZWB2*GT3SPBUF(ISWAP2+IGT3+JSP)
      ENDDO
      IGT3=IGT3+KEND

      ZALN=SPNUDQ*MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(NEN2-JLEV,JPRB)/REAL(NEN2-NEN1,JPRB)))
      DO JSP=KSTA,KEND
        IM=MVALUE(JSP+IOFF)
        IN=NVALUE(JSP+IOFF)
        ZD=REAL(IM**2,JPRB)+(REAL(IN*NDLON,JPRB)/REAL(NDGLG,JPRB))**2
        ZALN=ZALN*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD)/&
         &REAL(NEK1**2-NEK0**2,JPRB)) )
        ZAL=ZALN/(1.0_JPRB+ZALN)
        PSPGFL(JLEV,JSP,YQ%MPSP)=(1.0_JPRB-ZAL)*PSPGFL(JLEV,JSP,YQ%MPSP)+& 
          &ZAL*ZSPQ(JLEV,JSP)
       ENDDO
    ENDDO
  ENDIF

  ! Surface pressure
  DO JSP=KSTA,KEND   
    ZSPSP(JSP)=ZWB1*GT3SPBUF(ISWAP1+NS3D*NFLEVL*KEND+JSP)+&
     &ZWB2*GT3SPBUF(ISWAP2+NS3D*NFLEVL*KEND+JSP)
  ENDDO

  DO JSP=KSTA,KEND
    IM=MVALUE(JSP+IOFF)
    IN=NVALUE(JSP+IOFF)
    ZD=REAL(IM**2,JPRB)+(REAL(IN*NDLON,JPRB)/REAL(NDGLG,JPRB))**2
    ZALN=SPNUDSP*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD)/&
     &REAL(NEK1**2-NEK0**2,JPRB)) )
    ZAL=ZALN/(1.0_JPRB+ZALN)

    PSPSPG(JSP)=(1.0_JPRB-ZAL)*PSPSPG(JSP) +&
     &ZAL*ZSPSP(JSP)
  ENDDO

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
!cdir nodep
      PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVORE(JLEV,ISP))
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIDIVE(JLEV,ISP))
    ENDDO
    IF (LSLHD_W.AND.LSPC_FROM_DI) THEN
      ! * Additional diffusion done in the direct integration only.
      DO JLEV=1,NFLEVG
!cdir nodep
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVORE(JLEV,ISP))
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSDIVE(JLEV,ISP))
      ENDDO
    ENDIF

    ! * Temperature:
    IF (LSPT) THEN
      DO JLEV=1,NFLEVG
!cdir nodep
        PSPTG  (JLEV,JSP)=(PSPTG  (JLEV,JSP)&
         & +RCORDIT(JLEV)*PSPSPG(JSP)*ZDT*RDITE(JLEV,ISP))&
         & /(1.0_JPRB+ZDT*RDITE(JLEV,ISP))  
      ENDDO
    ENDIF

    ! * NH variables:
    IF(LNHDYN) THEN
      DO JLEV=1,NFLEVG
!cdir nodep
        PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIPDE(JLEV,ISP))
        PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP))
      ENDDO
      IF(LNHX)THEN
        DO JLEV=1,NFLEVG
!cdir nodep
          PSPSNHXG(JLEV,JSP)= &
           & PSPSNHXG(JLEV,JSP)/(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP))
        ENDDO
      ENDIF
      IF (LSLHD_SVD.AND.LSPC_FROM_DI) THEN
      ! * Additional diffusion of VD done in the direct integration only.
        DO JLEV=1,NFLEVG
!cdir nodep
          PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)/(1.0_JPRB+ZDT*RDSVDE(JLEV,ISP))
        ENDDO
      ENDIF
      IF (LNHX.AND.LSLHD_SVD.AND.LSPC_FROM_DI) THEN
        ! * Additional diffusion of aux VD done in the direct integration only.
        DO JLEV=1,NFLEVG
!cdir nodep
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
!cdir nodep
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
