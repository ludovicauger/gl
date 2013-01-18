SUBROUTINE ESPSC2R(KS3D,KSPEC2,KFLEV,KMPSP_Q,KOFFGT3BSP,LDESWLS,LDSPQ,LDSPSP, &
 & LDSPTENC,PEWB1,PEWB2,PNUDTFRAC,PNUDTENC,PGT3SPBUF, &
 & PSPVOR3,PSPDIV3,PSPT3,PSPGFL3,PSPSP3)

!**** *ESPSC2R* - Computes coupler for spectral nudging (temporal interpolation)

!     Purpose.
!     --------
!      Once given spectral couplers at two instants "t1" and "t2", provides interpolated
!      couplers at instants between "t1" and "t2".

!**   Interface.
!     ----------
!        *CALL* *ESPSC2R(...)

!        Explicit arguments :
!        --------------------
!         INPUT:
!          KS3D           : Number of 3D fields.
!          KSPEC2         : Number of spectral coefficients.
!          KFLEV          : Number of model levels.
!          KMPSP_Q        : position of humidity in GFL spectral arrays.
!          KOFFGT3BSP     : supposed to be half the size of PGT3SPBUF.
!          LDESWLS        : Logical to know if the time "t2" is at the beginning of
!                           the I/O work file or the buffer (.TRUE. in that case)
!                           or at the end of the I/O work file or buffer (.FALSE. in that case);
!                           "t1" and "t2" are instants where coupling files are provided.
!          LDSPQ          : T if spectral nudging is done for specific humidity.
!          LDSPSP         : T if spectral nudging is done for surface pressure and current proc.
!          PEWB1,PEWB2    : Weights for lateral boundary fields at times "t1" and "t2"
!                           in the temporal linear interpolation.
!          PNUDTFRAC      : Time fraction for spectral nudging.
!          PGT3SPBUF      : Couplers read on files at instants "t1" and "t2".

!         OUTPUT:
!          PSP[X]3G       : Temporally interpolated couplers for variable X.

!        Implicit arguments :
!        --------------------
!          See #include below.

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      K. Yessad and R. Radu (after ESPCM code).
!      Original: march 2011.

!     Modifications.
!     --------------
!     F.Voitus    Feb-2012: interpolation using temporal tendency of the spectral 
!                           coupling data   
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KS3D
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KMPSP_Q
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFFGT3BSP
LOGICAL           ,INTENT(IN)    :: LDESWLS
LOGICAL           ,INTENT(IN)    :: LDSPQ
LOGICAL           ,INTENT(IN)    :: LDSPSP
LOGICAL           ,INTENT(IN)    :: LDSPTENC
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEWB1
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEWB2
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNUDTFRAC
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNUDTENC
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3SPBUF(:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVOR3(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDIV3(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT3(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPGFL3(:,:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSP3(:)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISWAP1, ISWAP2, ISWAP3
INTEGER(KIND=JPIM) :: IGT3VOR, IGT3DIV, IGT3T, IGT3Q, IGT3SP, JSP, JLEV
REAL(KIND=JPRB) :: ZWB1, ZWB2, ZWB3, ZWBT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPSC2R',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (LDESWLS) THEN
  ISWAP1=KOFFGT3BSP
  ISWAP2=0
ELSE
  ISWAP1=0
  ISWAP2=KOFFGT3BSP
ENDIF
ISWAP3=2*KOFFGT3BSP

ZWBT=-(PNUDTENC/2.0_JPRB)*(PEWB1-PNUDTFRAC)&
     &*(PEWB2+PNUDTFRAC)

IF (LDSPTENC) THEN
  ZWB1=PEWB1-PNUDTFRAC-2.0_JPRB*ZWBT
  ZWB2=PEWB2+PNUDTFRAC+ZWBT
  ZWB3=ZWBT
ELSE
  ZWB1=PEWB1-PNUDTFRAC
  ZWB2=PEWB2+PNUDTFRAC
ENDIF


IF (LDSPTENC) THEN

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,JLEV,IGT3VOR,IGT3DIV,IGT3T,IGT3Q,IGT3SP)
  DO JSP=1,KSPEC2
    DO JLEV=1,KFLEV
      IGT3VOR=(JLEV-1)*KSPEC2
      IGT3DIV=(KFLEV+JLEV-1)*KSPEC2
      IGT3T=(2*KFLEV+JLEV-1)*KSPEC2
      ! GMV (vorticity, divergence, temperature):
      PSPVOR3(JLEV,JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3VOR+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3VOR+JSP)&
       & + ZWB3*PGT3SPBUF(ISWAP3+IGT3VOR+JSP)
      PSPDIV3(JLEV,JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3DIV+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3DIV+JSP)&
       & + ZWB3*PGT3SPBUF(ISWAP3+IGT3DIV+JSP)
      PSPT3(JLEV,JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3T+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3T+JSP)&
       & + ZWB3*PGT3SPBUF(ISWAP3+IGT3T+JSP)
      ! GFL (specific humidity):
      IF (LDSPQ) THEN
        IGT3Q=(3*KFLEV+JLEV-1)*KSPEC2
        PSPGFL3(JLEV,JSP,KMPSP_Q)=ZWB1*PGT3SPBUF(ISWAP1+IGT3Q+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3Q+JSP)&
         & + ZWB3*PGT3SPBUF(ISWAP3+IGT3Q+JSP)
      ENDIF
    ENDDO
    IF (LDSPSP) THEN
      ! GMVS (surface pressure):
      IGT3SP=KS3D*KFLEV*KSPEC2
      PSPSP3(JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3SP+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3SP+JSP)&
       & + ZWB3*PGT3SPBUF(ISWAP3+IGT3SP+JSP)
    ENDIF
  ENDDO
!$OMP END PARALLEL DO

ELSE

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,JLEV,IGT3VOR,IGT3DIV,IGT3T,IGT3Q,IGT3SP)
  DO JSP=1,KSPEC2
    DO JLEV=1,KFLEV
      IGT3VOR=(JLEV-1)*KSPEC2
      IGT3DIV=(KFLEV+JLEV-1)*KSPEC2
      IGT3T=(2*KFLEV+JLEV-1)*KSPEC2
      ! GMV (vorticity, divergence, temperature):
      PSPVOR3(JLEV,JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3VOR+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3VOR+JSP)
      PSPDIV3(JLEV,JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3DIV+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3DIV+JSP)
      PSPT3(JLEV,JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3T+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3T+JSP)
      ! GFL (specific humidity):
      IF (LDSPQ) THEN
        IGT3Q=(3*KFLEV+JLEV-1)*KSPEC2
        PSPGFL3(JLEV,JSP,KMPSP_Q)=ZWB1*PGT3SPBUF(ISWAP1+IGT3Q+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3Q+JSP)
      ENDIF
    ENDDO
    IF (LDSPSP) THEN
      ! GMVS (surface pressure):
      IGT3SP=KS3D*KFLEV*KSPEC2
      PSPSP3(JSP)=ZWB1*PGT3SPBUF(ISWAP1+IGT3SP+JSP)+ZWB2*PGT3SPBUF(ISWAP2+IGT3SP+JSP)
    ENDIF
  ENDDO
!$OMP END PARALLEL DO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPSC2R',1,ZHOOK_HANDLE)
END SUBROUTINE ESPSC2R
