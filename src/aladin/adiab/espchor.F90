SUBROUTINE ESPCHOR(CDCONF,KSTA,KEND,LDONEM,&
 & PSPVORG,PSPDIVG,PSPTG,PSPGFL,PSPSPG,&
 & PSPSPDG,PSPSVDG,PSPSNHXG,&
 & PSPTNDHD_VOR,PSPTNDHD_DIV,PSPTNDHD_T,PSPTNDHD_GFL)  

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
!                              PSPTNDHD_VOR - Vorticity   HD tendencies
!                              PSPTNDHD_DIV - Divergence  HD tendencies
!                              PSPTNDHD_T   - Temperature HD tendencies
!                              PSPTNDHD_GFL - GFL         HD tendencies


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
!        K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!        F. Vana  13-Jan-2009: better treatment for LSLHD_STATIC
!        F. Vana  13-Oct-2009: Optimization (improved vect., OpenMP)
!        Y. Seity 6-Fev-2010: Optimisations of spectral coupling part
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG   ,LSPT     ,NS3D     ,NFD2D    ,NFLEVL   ,&
 & NDGLG    ,NDLON
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT
USE YOMDYNA  , ONLY : LSLHD_STATIC ,LSLHD_W  ,LSLHD_SVD,LNHX
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE  ,RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE   ,RDSDIVE ,RDSVDE
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : NPME     ,MVALUE
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       ,YQ_NL
USE YOMCT3   , ONLY : NSTEP
USE YEMCT0   , ONLY : LESPCPL
USE YEMCT3   , ONLY : LESWLS   ,EWB1     ,EWB2
USE YEMSPCPL , ONLY : NEDLSTSP ,GT3SPBUF ,NEFRSPCPL ,NEK0 ,NEK1,&
            &NEN1,NEN2,SPNUDVOR,SPNUDDIV ,SPNUDT   ,SPNUDQ  ,SPNUDSP
USE YOMLDDH  , ONLY : LRDDHDYN
USE OML_MOD  , ONLY : OML_GET_NUM_THREADS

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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDHD_VOR(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDHD_DIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDHD_T(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTNDHD_GFL(:,:,:)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, IN, IOFF, JLEV, JSP, JGFL
INTEGER(KIND=JPIM) :: ITHRDS,IBLKS,JI_KSTA,I_KEND
INTEGER(KIND=JPIM) :: I3SIZE, ISTART,  ISWAP1, ISWAP2
INTEGER(KIND=JPIM) :: ISPLEN, ISPTOT, IGT3VOR, IGT3DIV, IGT3T, IGT3Q
INTEGER(KIND=JPIM) :: IFIELDS 
INTEGER(KIND=JPIM) :: ISP_VEC(KSTA:KEND)

REAL(KIND=JPRB) ::  ZSPVOR(NFLEVL,KSTA:KEND)
REAL(KIND=JPRB) ::  ZSPDIV(NFLEVL,KSTA:KEND)
REAL(KIND=JPRB) ::  ZSPT(NFLEVL,KSTA:KEND)
REAL(KIND=JPRB) ::  ZSPQ(NFLEVL,KSTA:KEND)
REAL(KIND=JPRB) ::  ZSPSP(KSTA:KEND)
REAL(KIND=JPRB) ::  ZD(KSTA:KEND)

REAL(KIND=JPRB) :: ZINC, ZWB1, ZWB2
REAL(KIND=JPRB) :: ZALVOR, ZALDIV, ZALT, ZALN, ZALQ, ZALSP
REAL(KIND=JPRB) :: ZALNLEV, ZALNSP
REAL(KIND=JPRB) :: ZINVNDGLG, ZINVNEK
REAL(KIND=JPRB) :: ZDT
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

!*       1.    Spectral Coupling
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
  ZINVNDGLG=1._JPRB/REAL(NDGLG,JPRB)
  ZINVNEK=1._JPRB/REAL(NEK1**2-NEK0**2,JPRB)

  ISPLEN=KEND-KSTA+1
  ISPTOT=NFLEVL*ISPLEN

  DO JSP=KSTA,KEND
    IM=MVALUE(JSP+IOFF)
    IN=NVALUE(JSP+IOFF)
    ! NEK0 and NEK1 are assumed to concern x-direction
    ZD(JSP)=REAL(IM**2,JPRB)+(REAL(IN*NDLON,JPRB)*ZINVNDGLG)**2
  ENDDO

  DO JLEV=1,NFLEVL

    ZALNLEV=MIN(1.0_JPRB,MAX(0.0_JPRB,REAL(NEN2-JLEV,JPRB)/REAL(NEN2-NEN1,JPRB)))

    IGT3VOR=(JLEV-1)*ISPLEN
    IGT3DIV=ISPTOT+(JLEV-1)*ISPLEN
    IGT3T=2*ISPTOT+(JLEV-1)*ISPLEN
    IGT3Q=3*ISPTOT+(JLEV-1)*ISPLEN

    DO JSP=KSTA,KEND

      ZALN=ZALNLEV*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD(JSP))*ZINVNEK))

      ! Vorticity
      ZSPVOR(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3VOR+JSP)+&
       &ZWB2*GT3SPBUF(ISWAP2+IGT3VOR+JSP)
      ZALVOR=ZALN*SPNUDVOR/(1.0_JPRB+ZALN*SPNUDVOR)
      PSPVORG(JLEV,JSP)=(1.0_JPRB-ZALVOR)*PSPVORG(JLEV,JSP) +&
       &ZALVOR*ZSPVOR(JLEV,JSP)


      ! Divergence
      ZSPDIV(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3DIV+JSP)+&
       &ZWB2*GT3SPBUF(ISWAP2+IGT3DIV+JSP)
      ZALDIV=ZALN*SPNUDDIV/(1.0_JPRB+ZALN*SPNUDDIV)
      PSPDIVG(JLEV,JSP)=(1.0_JPRB-ZALDIV)*PSPDIVG(JLEV,JSP) +&
       &ZALDIV*ZSPDIV(JLEV,JSP)

      ! Temperature
      ZSPT(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3T+JSP)+&
       &ZWB2*GT3SPBUF(ISWAP2+IGT3T+JSP)
      ZALT=ZALN*SPNUDT/(1.0_JPRB+ZALN*SPNUDT)
      PSPTG(JLEV,JSP)=(1.0_JPRB-ZALT)*PSPTG(JLEV,JSP) +&
       &ZALT*ZSPT(JLEV,JSP)

      ! Specific Humidity
      IF (YQ_NL%LSP) THEN
        ZSPQ(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3Q+JSP)+&
         &ZWB2*GT3SPBUF(ISWAP2+IGT3Q+JSP)
        ZALQ=ZALN*SPNUDQ/(1.0_JPRB+ZALN*SPNUDQ)
        PSPGFL(JLEV,JSP,YQ%MPSP)=(1.0_JPRB-ZALQ)*PSPGFL(JLEV,JSP,YQ%MPSP)+&
          &ZALQ*ZSPQ(JLEV,JSP)
      ENDIF

    ENDDO
  ENDDO

  IF(SPNUDSP>0._JPRB) THEN
    ! Surface pressure
    DO JSP=KSTA,KEND
      ZSPSP(JSP)=ZWB1*GT3SPBUF(ISWAP1+NS3D*NFLEVL*KEND+JSP)+&
       &ZWB2*GT3SPBUF(ISWAP2+NS3D*NFLEVL*KEND+JSP)
      ZALNSP=SPNUDSP*MIN(1.0_JPRB,MAX(0.0_JPRB,(REAL(NEK1**2,JPRB)-ZD(JSP))/&
       &REAL(NEK1**2-NEK0**2,JPRB)) )
      ZALSP=ZALNSP/(1.0_JPRB+ZALNSP)
      PSPSPG(JSP)=(1.0_JPRB-ZALSP)*PSPSPG(JSP) +&
       &ZALSP*ZSPSP(JSP)
    ENDDO
  ENDIF



ENDIF

!     ------------------------------------------------------------------

!*       2.    Horizontal diffusion
!              --------------------

IF (CDCONF == 'A') THEN
  
  ! I.0 Memory transfert for spectral HD tendencies
  IF (LRDDHDYN) THEN
    PSPTNDHD_VOR(1:NFLEVG,KSTA:KEND)=-PSPVORG(1:NFLEVG,KSTA:KEND)
    PSPTNDHD_DIV(1:NFLEVG,KSTA:KEND)=-PSPDIVG(1:NFLEVG,KSTA:KEND)
    PSPTNDHD_T(1:NFLEVG,KSTA:KEND)=-PSPTG(1:NFLEVG,KSTA:KEND)
    IF (YGFLC(JGFL)%LSP) PSPTNDHD_GFL(1:NFLEVG,KSTA:KEND,1)=&
     & - PSPGFL(1:NFLEVG,KSTA:KEND,1)
  ENDIF

  ZDT=ABS(TDT)
  CALL GSTATS(1031,0)

  DO JSP = KSTA, KEND
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP_VEC(JSP)=NPME(IM)+IN
  ENDDO

!$OMP PARALLEL&
!$OMP& PRIVATE(JLEV,JSP,IN,IM,ITHRDS,IBLKS,JI_KSTA,I_KEND)
  ITHRDS=OML_GET_NUM_THREADS()
  IBLKS=(KEND-KSTA+ITHRDS)/ITHRDS

!$OMP DO SCHEDULE(STATIC)
  
  DO JI_KSTA =KSTA,KEND,IBLKS
    I_KEND=MIN(KEND,JI_KSTA+IBLKS-1)

    ! * VOR,DIV:
    DO JSP=JI_KSTA,I_KEND
      DO JLEV=1,NFLEVG
!cdir nodep
        PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP) &
         & /(1.0_JPRB+ZDT*RDIVORE(JLEV,ISP_VEC(JSP)))
        PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP) &
         & /(1.0_JPRB+ZDT*RDIDIVE(JLEV,ISP_VEC(JSP)))
      ENDDO
    ENDDO
    ! * Additional diffusion
    IF (LSLHD_W.AND.(.NOT.LSLHD_STATIC)) THEN
      DO JSP=JI_KSTA,I_KEND
        DO JLEV=1,NFLEVG
!cdir nodep
          PSPVORG(JLEV,JSP)=PSPVORG(JLEV,JSP) &
           & /(1.0_JPRB+ZDT*RDSVORE(JLEV,ISP_VEC(JSP)))
          PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP) &
           & /(1.0_JPRB+ZDT*RDSDIVE(JLEV,ISP_VEC(JSP)))
        ENDDO
      ENDDO
    ENDIF

    ! * Temperature:
    IF (LSPT) THEN
      DO JSP=JI_KSTA,I_KEND
        DO JLEV=1,NFLEVG
!cdir nodep
          PSPTG  (JLEV,JSP)=(PSPTG  (JLEV,JSP)&
           & +RCORDIT(JLEV)*PSPSPG(JSP)*ZDT*RDITE(JLEV,ISP_VEC(JSP)))&
           & /(1.0_JPRB+ZDT*RDITE(JLEV,ISP_VEC(JSP)))  
        ENDDO
      ENDDO
    ENDIF

    ! * NH variables:
    IF(LNHDYN) THEN
      DO JSP=JI_KSTA,I_KEND
        DO JLEV=1,NFLEVG
!cdir nodep
          PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP) &
           & /(1.0_JPRB+ZDT*RDIPDE(JLEV,ISP_VEC(JSP)))
          PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP) &
           & /(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP_VEC(JSP)))
        ENDDO
      ENDDO
      IF(LNHX)THEN
        DO JSP=JI_KSTA,I_KEND
          DO JLEV=1,NFLEVG
!cdir nodep
            PSPSNHXG(JLEV,JSP)= PSPSNHXG(JLEV,JSP) &
             & /(1.0_JPRB+ZDT*RDIVDE(JLEV,ISP_VEC(JSP)))
          ENDDO
        ENDDO
      ENDIF
      ! * Additional diffusion of VD done in the direct integration only.
      IF (LSLHD_SVD.AND.(.NOT.LSLHD_STATIC)) THEN
        DO JSP=JI_KSTA,I_KEND
          DO JLEV=1,NFLEVG
!cdir nodep
            PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP) &
             & /(1.0_JPRB+ZDT*RDSVDE(JLEV,ISP_VEC(JSP)))
          ENDDO
        ENDDO
      ENDIF
      ! * Additional diffusion of aux VD done in the direct integration only.
      IF (LNHX.AND.LSLHD_SVD.AND.(.NOT.LSLHD_STATIC)) THEN
        DO JSP=JI_KSTA,I_KEND
          DO JLEV=1,NFLEVG
!cdir nodep
            PSPSNHXG(JLEV,JSP)= PSPSNHXG(JLEV,JSP) &
             & /(1.0_JPRB+ZDT*RDSVDE(JLEV,ISP_VEC(JSP)))
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    ! * GFL variables:
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LSP) THEN
        DO JSP=JI_KSTA,I_KEND
          DO JLEV=1,NFLEVG
            PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP) = &
             & PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP)/ &
             & (1.0_JPRB+ZDT*RDIGFLE(JLEV,ISP_VEC(JSP),YGFLC(JGFL)%MPSP))
          ENDDO
        ENDDO
      ENDIF
    ENDDO

  ENDDO
!$OMP END DO

!$OMP DO SCHEDULE(STATIC)
  ! * Log(prehyds):
!cdir nodep
  DO JSP=KSTA,KEND
    PSPSPG (JSP)=PSPSPG (JSP)/(1.0_JPRB+ZDT*RDISPE(ISP_VEC(JSP)))
  ENDDO
!$OMP END DO
!$OMP END PARALLEL

  CALL GSTATS(1031,1)
  
  ! I.1 Memory transfert for spectral HD tendencies
  IF (LRDDHDYN) THEN
    PSPTNDHD_VOR(1:NFLEVG,KSTA:KEND)=PSPTNDHD_VOR(1:NFLEVG,KSTA:KEND)&
     & + PSPVORG(1:NFLEVG,KSTA:KEND)
    PSPTNDHD_DIV(1:NFLEVG,KSTA:KEND)=PSPTNDHD_DIV(1:NFLEVG,KSTA:KEND)&
     & + PSPDIVG(1:NFLEVG,KSTA:KEND)
    PSPTNDHD_T(1:NFLEVG,KSTA:KEND)=PSPTNDHD_T(1:NFLEVG,KSTA:KEND)&
     & + PSPTG(1:NFLEVG,KSTA:KEND)
    IF (YGFLC(JGFL)%LSP) PSPTNDHD_GFL(1:NFLEVG,KSTA:KEND,1)=&
     & PSPTNDHD_GFL(1:NFLEVG,KSTA:KEND,1) + PSPGFL(1:NFLEVG,KSTA:KEND,1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCHOR',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCHOR
