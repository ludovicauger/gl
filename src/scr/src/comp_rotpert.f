C======================================================================
C
      PROGRAM ROTPERT
C
C======================================================================
C
C     Program to rotate/renormalize the initial perturbations for an
C     ensemble forecast.
C
C     Input: - unit= I_RM rotation matrix coefficients
C            - unit= I_SV  perturbations computed by IFS code
C     Output: - unit= I_OUT rotated perturbations with the correct format
C                     to create the initial conditions of the ensemble
C                     experiment
C
C     Authors: R. Buizza - F. Molteni   *ECMWF*
C
C     Original: 7 October  1992
C     Version:  2 November 1992
C     Modifications: R Buizza 22.10.93 To allow NSV different from NPERT
C                    R Buizza 1.4.96 F90 and Fujitsu
C                    N Wedi 23.07.96 Fujitsu,command line interface
C                    A Beck 27.4.2000 Sampling
C----------------------------------------------------------------------
      PARAMETER (NBYTES=4)
      CHARACTER*80 FILENAMESV1, FILENAMESV2, FILENAMERM1, FILENAMERM2,
     2             FILENAMERP, FILENAMERM, FILENAMESV

      LOGICAL LDEBU, LSVGRIB, LSIMPLEX
      LOGICAL LSAMP
      REAL,ALLOCATABLE :: COEFF1(:,:), COEFF2(:,:)
      REAL,ALLOCATABLE :: ZSPVOR(:,:,:), ZSPDIV(:,:,:), ZSPT(:,:,:)
      REAL,ALLOCATABLE :: ZSPQ(:,:,:)
      REAL,ALLOCATABLE :: ZSPP0(:,:)
      REAL,ALLOCATABLE :: ZSPVOR1(:,:,:), ZSPDIV1(:,:,:), ZSPT1(:,:,:)
      REAL,ALLOCATABLE :: ZSPQ1(:,:,:)
      REAL,ALLOCATABLE :: ZSPP01(:,:)
      REAL,ALLOCATABLE :: ZSPVOR2(:,:,:), ZSPDIV2(:,:,:), ZSPT2(:,:,:)
      REAL,ALLOCATABLE :: ZSPQ2(:,:,:)
      REAL,ALLOCATABLE :: ZSPP02(:,:)
      REAL,ALLOCATABLE :: ZSPVOR3(:,:), ZSPDIV3(:,:), ZSPT3(:,:)
      REAL,ALLOCATABLE :: ZSPQ3(:,:)
      REAL,ALLOCATABLE :: ZSPP03(:)
      INTEGER,ALLOCATABLE :: ISELSV1(:), ISELSV2(:)

      INTEGER GETOPT
      CHARACTER*128 CLARG
      CHARACTER CLOPT
      CHARACTER*3 ynens, ynsv, yres 
      CHARACTER*3 ynbasis
      CHARACTER*8 ynseed
      CHARACTER*2 ylev
      CHARACTER*1 ynsvhem,ynevo
C----------------------------------------------------------------------
      LSIMPLEX=.FALSE.
      LSVGRIB=.TRUE.
      LDEBU=.FALSE.
      LSAMP=.FALSE.
      IARG=0
      GET_LOOP:DO
        CLARG='0000000000'
        IOPTVAL=GETOPT('i:m:o:e:r:l:h:v:n:z:sdgy?',CLARG)
        CLOPT=CHAR(IOPTVAL)
        IF (IOPTVAL.EQ.-1) THEN
          IF(IARG.EQ.0) THEN
            print *,'NO OPTION SUPPLIED ...'
            print *,'USAGE: comp_rotpert -i svfile -m rotmatfile',
     S         ' -o rpertfile -e nens -r SVresol -l SVlevels',
     S         ' -h nsvhem -v nevo [-d if debug] [-g if not grib] ',
     S         ' [-s if simplex]',
     S         ' -n nbasis -z nseed [-y if sampling]'
            print *,'more help with "comp_rotpert -\?"'
            GOTO 999
          ELSE 
            EXIT GET_LOOP
          ENDIF
        ENDIF
        IF(CLOPT.EQ.'i') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMESV
        ENDIF
        IF(CLOPT.EQ.'m') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMERM
        ENDIF
        IF(CLOPT.EQ.'o') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMERP
        ENDIF
        IF(CLOPT.EQ.'e') THEN
          IARG=IARG+1
          ynens=CLARG(1:3)
          READ(ynens,'(I3)') NENS         
        ENDIF
        IF(CLOPT.EQ.'h') THEN
          IARG=IARG+1
          ynsvhem=CLARG(1:1)
          READ(ynsvhem,'(I1)') NSVHEM
        ENDIF 
        IF(CLOPT.EQ.'v') THEN
          IARG=IARG+1
          ynevo=CLARG(1:1)
          READ(ynevo,'(I1)') NEVO
        ENDIF
        IF(CLOPT.EQ.'r') THEN
          IARG=IARG+1
          yres=CLARG(1:3)
          READ(yres,'(I3)') NRESOL
          NSH=((NRESOL+1)*(NRESOL+2))/2
          NSH2=(NRESOL+1)*(NRESOL+2)
        ENDIF
        IF(CLOPT.EQ.'l') THEN
          IARG=IARG+1
          ylev=CLARG(1:2)
          READ(ylev,'(I2)') NLEV
        ENDIF
        IF(CLOPT.EQ.'n') THEN
          IARG=IARG+1
          ynbasis=CLARG(1:3)
          READ(ynbasis,'(I3)') NBASIS
        ENDIF
        IF(CLOPT.EQ.'z') THEN
          IARG=IARG+1
          ynseed=CLARG(1:8)
          READ(ynseed,'(I8)') NSEED
        ENDIF
        IF(CLOPT.EQ.'g') THEN
          IARG=IARG+1
          LSVGRIB=.FALSE.
        ENDIF
        IF(CLOPT.EQ.'d') THEN
          IARG=IARG+1
          LDEBU=.TRUE.      
        ENDIF
        IF(CLOPT.EQ.'s') THEN
          IARG=IARG+1
          LSIMPLEX=.TRUE.      
        ENDIF
        IF(CLOPT.EQ.'y') THEN
          IARG=IARG+1
          LSAMP=.TRUE.
        ENDIF
        IF(CLOPT.EQ.'?') THEN
          print *,
     S    'comp_rotpert rotate/renormalize the initial perturbations',
     S    'for an ensemble forecast'
          print *,'USAGE: comp_rotpert -i svfile -m rotmatfile',
     S         ' -o rpertfile -e nens -r SVresol -l SVlevels',
     S         ' -h nsvhem [-d if debug] [-g if not grib] ',
     S         ' [-s if simplex]',
     S         ' -n nbasis -z nseed [-y if sampling]'
          GOTO 999
        ENDIF
      ENDDO GET_LOOP

      IF( IARG.LT.7 ) THEN
        print *,'INSUFFICIENT OPTIONS SUPPLIED ...'
        print *,'USAGE: comp_rotpert -i svfile -m rotmatfile',
     S       ' -o rpertfile -e nens -r SVresol -l SVlevels',
     S       ' -h nsvhem [-d if debug] [-g if not grib] ',
     S       ' [-s if simplex]',
     S         ' -n nbasis -z nseed [-y if sampling]'
        print *,'more help with "comp_rotmat -\?"'
        GOTO 999
      ENDIF

      IF( LSIMPLEX ) THEN
        NPERT = NENS
        NSV = NENS - 1
      ELSE
        NPERT = NENS/2 
        NSV = NENS/2
      ENDIF

!
!--- SAMPLING: NPERT AND NSV INDEPENDENT OF NENS
!                    LSIMPLEX RESET TO .FALSE.

      IF ( LSAMP ) THEN
           NPERT = NBASIS
           NSV   = NBASIS
           LSIMPLEX = .FALSE.
      ENDIF

      WRITE (IOUPR,*) 'SAMPLING: LSIMPLEX=',LSIMPLEX,'LSAMP=',LSAMP
      WRITE (IOUPR,*) 'SAMPLING: NPERT=',NPERT,'NSV=',NSV
!
!---
!
C Allocate arrays ....

      ALLOCATE(COEFF1(NSV,NPERT))
      ALLOCATE(COEFF2(NSV,NPERT))
      ALLOCATE(ISELSV1(0:NSV))
      ALLOCATE(ISELSV2(0:NSV))

      ALLOCATE(ZSPVOR(NSH2,NLEV,NPERT))
      ALLOCATE(ZSPDIV(NSH2,NLEV,NPERT))
      ALLOCATE(ZSPT(NSH2,NLEV,NPERT))
      ALLOCATE(ZSPQ(NSH2,NLEV,NPERT))
      ALLOCATE(ZSPP0(NSH2,NPERT))

      ALLOCATE(ZSPVOR1(NSH2,NLEV,NSV))
      ALLOCATE(ZSPDIV1(NSH2,NLEV,NSV))
      ALLOCATE(ZSPT1(NSH2,NLEV,NSV))
      ALLOCATE(ZSPQ1(NSH2,NLEV,NSV))
      ALLOCATE(ZSPP01(NSH2,NSV))

      ALLOCATE(ZSPVOR2(NSH2,NLEV,NSV))
      ALLOCATE(ZSPDIV2(NSH2,NLEV,NSV))
      ALLOCATE(ZSPT2(NSH2,NLEV,NSV))
      ALLOCATE(ZSPQ2(NSH2,NLEV,NSV))
      ALLOCATE(ZSPP02(NSH2,NSV))

      ALLOCATE(ZSPVOR3(NSH2,NLEV))
      ALLOCATE(ZSPDIV3(NSH2,NLEV))
      ALLOCATE(ZSPT3(NSH2,NLEV))
      ALLOCATE(ZSPQ3(NSH2,NLEV))
      ALLOCATE(ZSPP03(NSH2))

C
C     1. Initialization
C
C     1.1 Initialize rotation matrices
C
      DO JSV=1,NSV
        DO JPERT=1,NPERT
          COEFF1(JSV,JPERT)=0.
          COEFF2(JSV,JPERT)=0.
        END DO
      END DO
C
C     1.2 Initialize spectral arrays
C
      DO JSV=1,NSV
        DO JLEV=1,NLEV
          DO JSH=1,NSH2
            ZSPVOR1(JSH,JLEV,JSV)=0.0
            ZSPDIV1(JSH,JLEV,JSV)=0.0
            ZSPT1  (JSH,JLEV,JSV)=0.0
            ZSPQ1  (JSH,JLEV,JSV)=0.0
            ZSPVOR2(JSH,JLEV,JSV)=0.0
            ZSPDIV2(JSH,JLEV,JSV)=0.0
            ZSPT2  (JSH,JLEV,JSV)=0.0
            ZSPQ2  (JSH,JLEV,JSV)=0.0
          END DO
        END DO
      END DO
      DO JSV=1,NSV
        DO JSH=1,NSH2
          ZSPP01(JSH,JSV)=0.0
          ZSPP02(JSH,JSV)=0.0
        END DO
      END DO
      DO JPERT=1,NPERT
        DO JLEV=1,NLEV
          DO JSH=1,NSH2
            ZSPVOR(JSH,JLEV,JPERT)=0.0
            ZSPDIV(JSH,JLEV,JPERT)=0.0
            ZSPT  (JSH,JLEV,JPERT)=0.0
            ZSPQ  (JSH,JLEV,JPERT)=0.0
          END DO
        END DO
      END DO
      DO JPERT=1,NPERT
        DO JSH=1,NSH2
          ZSPP0(JSH,JPERT)=0.0
        END DO
      END DO
C
C     1.2 Define units
C         - I_RM1: input unit for NH rotation matrix
C         - I_SV1: input unit for NH singular vectors
C         - I_RM2: input unit for SH rotation matrix
C         - I_SV2: input unit for SH singular vectors
C         - IOUPR: output unit for prints
C
      I_RM1= 1
      IF(.NOT.LSVGRIB) I_SV1= 2
      I_RM2=11
      IF(.NOT.LSVGRIB) I_SV2=12
      I_OUT= 3
      IOUPR= 6
C
C     1.3 Define input/output filenames
C
      ILEN=INDEX(FILENAMESV,' ')-1 
      FILENAMESV1=FILENAMESV
      FILENAMESV2=FILENAMESV(1:ILEN)//'s'
      FILENAMERM1=FILENAMERM
      IF((NEVO.EQ.0).or.(NEVO.EQ.3))
     &       FILENAMERM2=FILENAMERM(1:ILEN)//'s'
      IF((NEVO.EQ.1).or.(NEVO.EQ.3))  
     &       FILENAMERM2=FILENAMERM(1:ILEN)//'se'
C
      IF((NSVHEM.EQ.1).OR.(NSVHEM.EQ.3)) THEN
        WRITE(IOUPR,9910) I_SV1,FILENAMESV1
        WRITE(IOUPR,9911) I_RM1,FILENAMERM1
      ENDIF
      IF((NSVHEM.EQ.2).OR.(NSVHEM.EQ.3)) THEN
        WRITE(IOUPR,9912) I_SV2,FILENAMESV2
        WRITE(IOUPR,9913) I_RM2,FILENAMERM2
      ENDIF
C
C     1.4 Open input/output files
C
      IF((NSVHEM.EQ.1).OR.(NSVHEM.EQ.3)) THEN
        IF(LSVGRIB) THEN
          KRET=0
          CALL PBOPEN(I_SV1,FILENAMESV1,'R',KRET)
          IF(KRET.NE.0) THEN
            WRITE(6,'('' >> ROTPERT: PBOPEN FAILED on first SVs'')')
            WRITE(6,'(''             KRET='',I10)') KRET
            STOP 'PBOPEN FAILED'
          ENDIF
        ELSE
          OPEN(UNIT=I_SV1,FORM='UNFORMATTED',
     2         FILE=FILENAMESV1)
        ENDIF
        OPEN(UNIT=I_RM1,FORM='UNFORMATTED',
     2       FILE=FILENAMERM1)
      ENDIF
      IF((NSVHEM.EQ.2).OR.(NSVHEM.EQ.3)) THEN
        IF(LSVGRIB) THEN
          KRET=0
          CALL PBOPEN(I_SV2,FILENAMESV2,'R',KRET)
          IF(KRET.NE.0) THEN
            WRITE(6,'('' >> ROTPERT: PBOPEN FAILED on second SVs'')')
            WRITE(6,'(''             KRET='',I10)') KRET
            STOP 'PBOPEN FAILED'
          ENDIF
        ELSE
          OPEN(UNIT=I_SV2,FORM='UNFORMATTED',
     2         FILE=FILENAMESV2)
        ENDIF
        OPEN(UNIT=I_RM2,FORM='UNFORMATTED',
     2       FILE=FILENAMERM2)
      ENDIF
      OPEN(UNIT=I_OUT,FORM='UNFORMATTED',
     2     FILE=FILENAMERP)

      IF (NEVO==3) GOTO 222
C----------------------------------------------------------------------
C
C     2. Read rotation indices/coefficients
C
C     NB: vector ISELSV from 0 to NSV for compatibility with loop 311
C
      WRITE(IOUPR,'('' >> ROTPERT: read rotation matrix'')')
      IF((NSVHEM.EQ.1).OR.(NSVHEM.EQ.3)) THEN
        ISELSV1(0)=0
        CALL READROT (I_RM1,NSV,NPERT,ISELSV1(1),COEFF1)
      ENDIF
      IF((NSVHEM.EQ.2).OR.(NSVHEM.EQ.3)) THEN
        ISELSV2(0)=0
        CALL READROT (I_RM2,NSV,NPERT,ISELSV2(1),COEFF2)
      ENDIF
C----------------------------------------------------------------------
C
C     3. Read SVs
C
      WRITE(IOUPR,'('' >> ROTPERT: read SVs'')')
      IF((NSVHEM.EQ.1).OR.(NSVHEM.EQ.3)) THEN
C
C     3.1 Open unit I_SV1: file with the NH SVs in MONTECARLO format
C
        IF(.NOT.LSVGRIB) READ(I_SV1) IRITZREAD1
C
C       IRITZREAD1: number of acceptable eigenvectors read from the NAG
C                   Lanczos working unit I_SV
C
C     3.2 Read the SVs
C
        DO JSV=1,NSV
          NREAD=ISELSV1(JSV)-ISELSV1(JSV-1)
          DO JREAD=1,NREAD
            IF(LSVGRIB) THEN
              CALL READ_SV_GRIB (IOUPR,I_SV1,NSH2,NLEV,NBYTES,LDEBU,
     2              ZSPVOR1(1,1,JSV),ZSPDIV1(1,1,JSV),ZSPT1(1,1,JSV),
     3              ZSPQ1(1,1,JSV),ZSPP01(1,JSV))
            ELSE
              CALL READ_SV (I_SV1,NSH2,NLEV,
     2              ZSPVOR1(1,1,JSV),ZSPDIV1(1,1,JSV),ZSPT1(1,1,JSV),
     3              ZSPQ1(1,1,JSV),ZSPP01(1,JSV))
            ENDIF
          END DO 
        END DO
      ENDIF
      IF((NSVHEM.EQ.2).OR.(NSVHEM.EQ.3)) THEN
C
C     3.3 Open unit I_SV2: file with the SH SVs in MONTECARLO format
C
        IF(.NOT.LSVGRIB) READ(I_SV2) IRITZREAD2
C
C       IRITZREAD2: number of acceptable eigenvectors read from the NAG
C                   Lanczos working unit I_SV
C
C     3.4 Read the SVs
C
        DO JSV=1,NSV
          NREAD=ISELSV2(JSV)-ISELSV2(JSV-1)
          DO JREAD=1,NREAD
            IF(LSVGRIB) THEN
              CALL READ_SV_GRIB (IOUPR,I_SV2,NSH2,NLEV,NBYTES,LDEBU,
     2              ZSPVOR2(1,1,JSV),ZSPDIV2(1,1,JSV),ZSPT2(1,1,JSV),
     3              ZSPQ2(1,1,JSV),ZSPP02(1,JSV))
            ELSE
              CALL READ_SV (I_SV2,NSH2,NLEV,
     2              ZSPVOR2(1,1,JSV),ZSPDIV2(1,1,JSV),ZSPT2(1,1,JSV),
     3              ZSPQ2(1,1,JSV),ZSPP02(1,JSV))
            ENDIF
          END DO
        END DO
      ENDIF

!
!--- BEGIN: SAMPLING
!

!******************************************************************
!******************************************************************
!******************************************************************
!--- INSERT FOR MULTIVARIATE NORMAL SAMPLE

!--------------------------------
      SAMP: IF ( LSAMP ) THEN 
!--------------------------------

      CALL MATPRT (COEFF1,NSV,NPERT,NSV,NPERT,'COEFF1-MAT',IOUPR)
      CALL MATPRT (COEFF2,NSV,NPERT,NSV,NPERT,'COEFF2-MAT',IOUPR)

!----------------------------------------
!--- TEST THE ROTATION MATRICES IN DETAIL
!----------------------------------------

      DEALLOCATE ( ZSPVOR3 , ZSPDIV3 )
      ALLOCATE   ( ZSPVOR3 (NPERT,NSV) , ZSPDIV3 (NSV,NSV) ) 
      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0

!--- COEFF1 COEFF1^T (THIS IS R_1) 

      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0
      ZSPVOR3 (:,:) = TRANSPOSE ( COEFF1 (:,:) ) 
      ZSPDIV3 (:,:) = MATMUL ( COEFF1 (:,:) , ZSPVOR3 (:,:) ) 
      ZSPDIV3 (:,:) = (1.0/FLOAT(NPERT)) * ZSPDIV3 (:,:) 
      CALL MATPRT ( ZSPDIV3,NSV,NSV,NSV,NSV,'R_1 R_1^T/L',IOUPR) 

!--- COEFF2 COEFF2^T (THIS IS R_2) 

      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0
      ZSPVOR3 (:,:) = TRANSPOSE ( COEFF2 (:,:) ) 
      ZSPDIV3 (:,:) = MATMUL ( COEFF2 (:,:) , ZSPVOR3 (:,:) ) 
      ZSPDIV3 (:,:) = (1.0/FLOAT(NPERT)) * ZSPDIV3 (:,:) 
      CALL MATPRT ( ZSPDIV3,NSV,NSV,NSV,NSV,'R_2 R_2^T/L',IOUPR) 

!--- COEFF1 COEFF2^T (THIS IS R) 

      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0
      ZSPVOR3 (:,:) = TRANSPOSE ( COEFF2 (:,:) ) 
      ZSPDIV3 (:,:) = MATMUL ( COEFF1 (:,:) , ZSPVOR3 (:,:) ) 
      ZSPDIV3 (:,:) = (1.0/FLOAT(NPERT)) * ZSPDIV3 (:,:) 
      CALL MATPRT ( ZSPDIV3,NSV,NSV,NSV,NSV,'R_1 R_2^T/L',IOUPR) 

!--- RESTORE THE WORKING MATRICES 

      DEALLOCATE ( ZSPVOR3 , ZSPDIV3 )
      ALLOCATE ( ZSPVOR3 (NSH2,NLEV) ) 
      ALLOCATE ( ZSPDIV3 (NSH2,NLEV) ) 
      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0

!----------------------------------------
!--- END OF TESTING THE ROTATION MATRICES 
!----------------------------------------

!--- DETERMINE THE OVERALL SCALING (THROUGH R R^T) 
!    AND REFILL THE ROTATION MATRIX 

!--- TRACE OF R_1 R_1^T AND R_2 R_2^T (NSV X NSV) 

      TRACE1 = 0.0
      TRACE2 = 0.0
      DO I = 1 , NSV 
      DO J = 1 , NPERT
         TRACE1 = TRACE1 + COEFF1 (I,J) * COEFF1 (I,J) 
         TRACE2 = TRACE2 + COEFF2 (I,J) * COEFF2 (I,J) 
      ENDDO 
      ENDDO 

!--- MEAN ELEMENT ON THE DIAGONAL OF R_1 R_1^T AND R_2 R_2^T 

      DELTA1 = TRACE1 / FLOAT ( NSV ) 
      DELTA2 = TRACE2 / FLOAT ( NSV ) 

      WRITE (IOUPR,*) 'DELTA1 = ', DELTA1 
      WRITE (IOUPR,*) 'DELTA2 = ', DELTA2 

!--- DERIVED SCALING FOR MULTIVARIATE

      BETA1 = SQRT ( DELTA1 / FLOAT ( NPERT ) )
      BETA2 = SQRT ( DELTA2 / FLOAT ( NPERT ) )

      WRITE (IOUPR,*) 'BETA1 = ' , BETA1
      WRITE (IOUPR,*) 'BETA2 = ' , BETA2 

      WRITE (IOUPR,*) 'NSVHEM= ' , NSVHEM

      IF ( NSVHEM.EQ.1 ) BETA = BETA1
      IF ( NSVHEM.EQ.2 ) BETA = BETA2  
      IF ( NSVHEM.EQ.3 ) BETA = (BETA1+BETA2)/2.0

      WRITE (IOUPR,*) 'BETA = ' , BETA

!--- DEALLOCATE AND REALLOCATE FIELDS

      DEALLOCATE ( COEFF1,COEFF2 ) 
      DEALLOCATE ( ZSPVOR,ZSPDIV,ZSPT,ZSPQ,ZSPP0 ) 
      DEALLOCATE ( ZSPP03 ) 

      NPERT = NENS 

      ALLOCATE (COEFF1(NSV,NPERT))
      ALLOCATE (COEFF2(NSV,NPERT))
      ALLOCATE (ZSPP03(NSV)) 

      ALLOCATE (ZSPVOR(NSH2,NLEV,NPERT))
      ALLOCATE (ZSPDIV(NSH2,NLEV,NPERT))
      ALLOCATE (ZSPT(NSH2,NLEV,NPERT))
      ALLOCATE (ZSPQ(NSH2,NLEV,NPERT))
      ALLOCATE (ZSPP0(NSH2,NPERT))

!--- FILL COEFF1 AND COEFF2 WITH MULTIVARIATE NORMAL

      COEFF1 (:,:) = 0.0  
      COEFF2 (:,:) = 0.0
     
      IZIRG = NSEED

      IF (NEVO.EQ.1) IZIRG = IZIRG * 2

      CALL G05CBF ( IZIRG )

      ZZZM = 0.0
      
      IF((NSVHEM.EQ.1).OR.(NSVHEM.EQ.3)) THEN
         DO J = 1 , NPERT
          ZSPP03 (:) = 0.0
          CALL RNDVEC ( ZSPP03,NSV,ZZZM,BETA )
          COEFF1 (:,J) = ZSPP03 (:)
        ENDDO
      ENDIF

      IF((NSVHEM.EQ.2).OR.(NSVHEM.EQ.3)) THEN
         DO J = 1 , NPERT
          ZSPP03 (:) = 0.0      
          CALL RNDVEC ( ZSPP03,NSV,ZZZM,BETA )
          COEFF2 (:,J) = ZSPP03 (:)
         ENDDO
      ENDIF

!-- NOT TOO LARGE COEFFICIENTS 

      DO I = 1 , NSV 
      DO J = 1 , NPERT
         IF (ABS(COEFF1 (I,J))> 3.*BETA )
     & COEFF1 (I,J)=SIGN(1.0,COEFF1 (I,J))*3.*BETA
         IF (ABS(COEFF2 (I,J))> 3.*BETA )
     & COEFF2 (I,J)=SIGN(1.0,COEFF2 (I,J))*3.*BETA
      ENDDO 
      ENDDO 

!--- CHECK THE MEAN ELEMENTS OF 1/M Q Q^T

      TRACE1 = 0.0
      TRACE2 = 0.0
      DO I = 1 , NSV 
      DO J = 1 , NPERT
         TRACE1 = TRACE1 + COEFF1 (I,J) * COEFF1 (I,J) 
         TRACE2 = TRACE2 + COEFF2 (I,J) * COEFF2 (I,J) 
      ENDDO 
      ENDDO 
      DELTA1 = TRACE1 / FLOAT ( NSV ) 
      DELTA2 = TRACE2 / FLOAT ( NSV ) 
      BETA1 = SQRT ( DELTA1 / FLOAT ( NPERT ) )
      BETA2 = SQRT ( DELTA2 / FLOAT ( NPERT ) )
      WRITE (IOUPR,*) 'CHECKING BETA1 = ' , BETA1
      WRITE (IOUPR,*) 'CHECKING BETA2 = ' , BETA2       

      CALL MATPRT (COEFF1,NSV,NPERT,NSV,NPERT,'COEFF1-NEW',IOUPR)
      CALL MATPRT (COEFF2,NSV,NPERT,NSV,NPERT,'COEFF2-NEW',IOUPR)
      
!--- RESTORE ZSSPP03

      DEALLOCATE  ( ZSPP03 ) 
      ALLOCATE    ( ZSPP03 (NSH2) )

!----------------------------------------
!--- TEST THE RANDOM MATRICES IN DETAIL
!----------------------------------------

      DEALLOCATE ( ZSPVOR3 , ZSPDIV3 )
      ALLOCATE   ( ZSPVOR3 (NPERT,NSV) , ZSPDIV3 (NSV,NSV) ) 
      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0

!--- COEFF1 COEFF1^T (THIS IS Q_1) 

      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0
      ZSPVOR3 (:,:) = TRANSPOSE ( COEFF1 (:,:) ) 
      ZSPDIV3 (:,:) = MATMUL ( COEFF1 (:,:) , ZSPVOR3 (:,:) ) 
      ZSPDIV3 (:,:) = (1.0/FLOAT(NPERT)) * ZSPDIV3 (:,:) 
      CALL MATPRT ( ZSPDIV3,NSV,NSV,NSV,NSV,'Q_1 Q_1^T/M',IOUPR) 

!--- COEFF2 COEFF2^T (THIS IS Q_2) 

      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0
      ZSPVOR3 (:,:) = TRANSPOSE ( COEFF2 (:,:) ) 
      ZSPDIV3 (:,:) = MATMUL ( COEFF2 (:,:) , ZSPVOR3 (:,:) ) 
      ZSPDIV3 (:,:) = (1.0/FLOAT(NPERT)) * ZSPDIV3 (:,:) 
      CALL MATPRT ( ZSPDIV3,NSV,NSV,NSV,NSV,'Q_2 Q_2^T/M',IOUPR) 

!--- COEFF1 COEFF2^T (THIS IS Q) 

      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0
      ZSPVOR3 (:,:) = TRANSPOSE ( COEFF2 (:,:) ) 
      ZSPDIV3 (:,:) = MATMUL ( COEFF1 (:,:) , ZSPVOR3 (:,:) ) 
      ZSPDIV3 (:,:) = (1.0/FLOAT(NPERT)) * ZSPDIV3 (:,:) 
      CALL MATPRT ( ZSPDIV3,NSV,NSV,NSV,NSV,'Q_1 Q_2^T/M',IOUPR) 

!--- RESTORE THE WORKING MATRICES 

      DEALLOCATE ( ZSPVOR3 , ZSPDIV3 )
      ALLOCATE ( ZSPVOR3 (NSH2,NLEV) ) 
      ALLOCATE ( ZSPDIV3 (NSH2,NLEV) ) 
      ZSPVOR3 (:,:) = 0.0 
      ZSPDIV3 (:,:) = 0.0

!----------------------------------------
!--- END OF TESTING THE RANDOM MATRICES 
!----------------------------------------

!-----------------
      ENDIF SAMP
!-----------------


!******************************************************************
!******************************************************************
!******************************************************************

!
!--- END: SAMPLING
!

C----------------------------------------------------------------------
C
C     4. Rotation
C
      WRITE(IOUPR,'('' >> ROTPERT: do the phase-space rotation'')')
      CALL ROTATE (NSV,NPERT,NLEV*NSH2,COEFF1,COEFF2,
     2             ZSPVOR1,ZSPVOR2,ZSPVOR)
      CALL ROTATE (NSV,NPERT,NLEV*NSH2,COEFF1,COEFF2,
     2             ZSPDIV1,ZSPDIV2,ZSPDIV)
      CALL ROTATE (NSV,NPERT,NLEV*NSH2,COEFF1,COEFF2,
     2             ZSPT1,ZSPT2,ZSPT)
      CALL ROTATE (NSV,NPERT,NSH2,COEFF1,COEFF2,
     2             ZSPP01,ZSPP02,ZSPP0)
C----------------------------------------------------------------------
C when perturbations based on evolved SVs are used, first read the
C the perturbations based on initial SVs
C
      IF(NEVO.EQ.1) THEN
      WRITE(IOUPR,*) 'add ESV to SV perturbations' 
C
        REWIND(I_OUT)
        READ (I_OUT) NNPERT,NNLEV,NNRESOL,NNSH2
        WRITE(IOUPR,*) NNPERT,NNLEV,NNRESOL,NNSH2
C  
        DO JPERT=1,NPERT
          READ(I_OUT) ((ZSPVOR3(JN,JLEV),JLEV=1,NLEV),JN=1,NSH2)
          READ(I_OUT) ((ZSPDIV3(JN,JLEV),JLEV=1,NLEV),JN=1,NSH2)
          READ(I_OUT) ((ZSPT3  (JN,JLEV),JLEV=1,NLEV),JN=1,NSH2)
          READ(I_OUT) ( ZSPP03 (JN)                  ,JN=1,NSH2)
          DO JN=1,NSH2
            DO JLEV=1,NLEV
               ZSPVOR(JN,JLEV,JPERT)=ZSPVOR(JN,JLEV,JPERT)+
     &                               ZSPVOR3(JN,JLEV)
               ZSPDIV(JN,JLEV,JPERT)=ZSPDIV(JN,JLEV,JPERT)+
     &                               ZSPDIV3(JN,JLEV)
               ZSPT  (JN,JLEV,JPERT)=ZSPT  (JN,JLEV,JPERT)+
     &                               ZSPT3 (JN,JLEV)
            ENDDO
          ENDDO
          DO JN=1,NSH2
            ZSPP0 (JN,JPERT)=ZSPP0 (JN,JPERT)+ZSPP03 (JN)
          ENDDO
        END DO
      ENDIF

222   CONTINUE

      IF(NEVO==3) THEN
        WRITE(IOUPR,*) 'NPERT = ',NPERT
        WRITE(IOUPR,*) 'create plus/minus from NPERT perturbations'
         
C
        REWIND(I_OUT)
        READ (I_OUT) NNPERT,NNLEV,NNRESOL,NNSH2
        WRITE(IOUPR,*) NNPERT,NNLEV,NNRESOL,NNSH2
C  
        DO JPERT=1,NPERT
          READ(I_OUT) ((ZSPVOR(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
          READ(I_OUT) ((ZSPDIV(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
          READ(I_OUT) ((ZSPT  (JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
          READ(I_OUT) ( ZSPP0 (JN,JPERT)                  ,JN=1,NSH2)
        END DO
      ENDIF
      
C
      REWIND(I_OUT)
C----------------------------------------------------------------------
C
C     5. Output for creation of IC of an ensemble forecast
C
      IF (NEVO==3) THEN
        WRITE(IOUPR,'('' >> ROTPERT: write plus/minus perturbations'')')
        CALL OUTENSEMBLE_PM (NRESOL, NSH2, NLEV, NPERT,
     2                       ZSPVOR,ZSPDIV,ZSPT,ZSPP0,I_OUT)
      ELSE

        WRITE(IOUPR,'('' >> ROTPERT: write rotated perturbations'')')
        CALL OUTENSEMBLE (NRESOL, NSH2, NLEV, NPERT,
     2                    ZSPVOR,ZSPDIV,ZSPT,ZSPP0,I_OUT)
      ENDIF
C----------------------------------------------------------------------
C
C     6 Close input/output files
C
      IF((NSVHEM.EQ.1).OR.(NSVHEM.EQ.3)) THEN
        IF(LSVGRIB) THEN
          KRET=0
          CALL PBCLOSE(I_SV1,KRET)
          IF(KRET.NE.0) THEN
            WRITE(6,'('' ROTPERT: PBCLOSE FAILED on first SVs'')')
            WRITE(6,'(''          KRET='',I10)') KRET
            STOP 'PBCLOSE FAILED'
          ENDIF
        ELSE
          CLOSE(I_SV1)
        ENDIF
        CLOSE(I_RM1)
      ENDIF
      IF((NSVHEM.EQ.2).OR.(NSVHEM.EQ.3)) THEN
        IF(LSVGRIB) THEN
          KRET=0
          CALL PBCLOSE(I_SV2,KRET)
          IF(KRET.NE.0) THEN
            WRITE(6,'('' ROTPERT: PBCLOSE FAILED on second SVs'')')
            WRITE(6,'(''          KRET='',I10)') KRET
            STOP 'PBCLOSE FAILED'
          ENDIF
        ELSE
          CLOSE(I_SV2)
        ENDIF
        CLOSE(I_RM2)
      ENDIF
      CLOSE(I_OUT)
C----------------------------------------------------------------------
 9910 FORMAT(' >> ROTPERT: NH SV file - unit= ',I8,' - file= ',A55)
 9911 FORMAT(' >> ROTPERT: NH RM file - unit= ',I8,' - file= ',A55)
 9912 FORMAT(' >> ROTPERT: SH SV file - unit= ',I8,' - file= ',A55)
 9913 FORMAT(' >> ROTPERT: SH RM file - unit= ',I8,' - file= ',A55)
C----------------------------------------------------------------------

      GOTO 1000

 999  CONTINUE
      CALL SETRCD(1)

 1000 CONTINUE

      DEALLOCATE(COEFF1)
      DEALLOCATE(COEFF2)
      DEALLOCATE(ISELSV1)
      DEALLOCATE(ISELSV2)

      DEALLOCATE(ZSPVOR)
      DEALLOCATE(ZSPDIV)
      DEALLOCATE(ZSPT)
      DEALLOCATE(ZSPQ)
      DEALLOCATE(ZSPP0)

      DEALLOCATE(ZSPVOR1)
      DEALLOCATE(ZSPDIV1)
      DEALLOCATE(ZSPT1)
      DEALLOCATE(ZSPQ1)
      DEALLOCATE(ZSPP01)

      DEALLOCATE(ZSPVOR2)
      DEALLOCATE(ZSPDIV2)
      DEALLOCATE(ZSPT2)
      DEALLOCATE(ZSPQ2)
      DEALLOCATE(ZSPP02)

      DEALLOCATE(ZSPVOR3)
      DEALLOCATE(ZSPDIV3)
      DEALLOCATE(ZSPT3)
      DEALLOCATE(ZSPQ3)
      DEALLOCATE(ZSPP03)

      STOP
      END

C----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE OUTENSEMBLE (NRESOL,NSH2,NLEV,NPERT,
     2                        SPVOR,SPDIV,SPT,SPP0,IOUT)
C
C======================================================================
C     Write on the output file with unit IOUT the field FIELD
C----------------------------------------------------------------------
      REAL SPVOR(NSH2,NLEV,NPERT),
     2     SPDIV(NSH2,NLEV,NPERT),
     3     SPT  (NSH2,NLEV,NPERT),
     4     SPP0 (NSH2,NPERT)
C----------------------------------------------------------------------
C
C     1. Output (change index order from (NSH2,NLEV) to (NLEV,NSH2)
C
      WRITE (IOUT) NPERT,NLEV,NRESOL,NSH2
C
      DO JPERT=1,NPERT
        WRITE(IOUT) ((SPVOR(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ((SPDIV(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ((SPT  (JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ( SPP0 (JN,     JPERT)             ,JN=1,NSH2)
      END DO
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------

C======================================================================
C
      SUBROUTINE OUTENSEMBLE_PM (NRESOL,NSH2,NLEV,NPERT,
     2                        SPVOR,SPDIV,SPT,SPP0,IOUT)
C
C======================================================================
C     Write on the output file with unit IOUT the field FIELD
C----------------------------------------------------------------------
      REAL SPVOR(NSH2,NLEV,NPERT),
     2     SPDIV(NSH2,NLEV,NPERT),
     3     SPT  (NSH2,NLEV,NPERT),
     4     SPP0 (NSH2,NPERT),FAC
C----------------------------------------------------------------------
C
C     1. Output (change index order from (NSH2,NLEV) to (NLEV,NSH2)
C
      WRITE (IOUT) NPERT*2,NLEV,NRESOL,NSH2
C
      FAC=-1.0
C
      DO JPERT=1,NPERT
        WRITE(IOUT) ((SPVOR(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ((SPDIV(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ((SPT  (JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ( SPP0 (JN,     JPERT)             ,JN=1,NSH2)

        WRITE(IOUT) ((FAC*SPVOR(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ((FAC*SPDIV(JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ((FAC*SPT  (JN,JLEV,JPERT),JLEV=1,NLEV),JN=1,NSH2)
        WRITE(IOUT) ( FAC*SPP0 (JN,     JPERT)             ,JN=1,NSH2)
      END DO
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE READROT (I_IN,NSV,NPERT,ISELSV,COEFF)
C
C======================================================================
C     Read the matrix of the rotation coefficients
C----------------------------------------------------------------------
      INTEGER ISELSV(NSV)
      REAL COEFF(NSV,NPERT)
C----------------------------------------------------------------------
      READ(I_IN) ISELSV
C
      DO JPERT=1,NPERT
        READ(I_IN) (COEFF(JSV,JPERT),JSV=1,NSV)
      END DO
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------


c======================================================================
      SUBROUTINE READ_SV (I_IN,NSH2,NLEV,
     2                    ZSPVOR,ZSPDIV,ZSPT,ZSPQ,ZSPP0)
c======================================================================
C        Read the eigenvectors computed by IFS-LANCZOS
C----------------------------------------------------------------------
      REAL ZSPVOR(NSH2,NLEV)
     2    ,ZSPDIV(NSH2,NLEV)
     3    ,ZSPT(NSH2,NLEV)
     4    ,ZSPQ(NSH2,NLEV)
     5    ,ZSPP0(NSH2)
C----------------------------------------------------------------------
C
C     1. Read 1 field (SV)
C
      READ(I_IN) JEIGEN, ZRITZ, ZBND
C
      DO JLEV=1,NLEV
        READ(I_IN) LEV, LVAR, (ZSPVOR(JN,JLEV), JN=1,NSH2)
      END DO   
      DO JLEV=1,NLEV
        READ(I_IN) LEV, LVAR, (ZSPDIV(JN,JLEV), JN=1,NSH2)
      END DO   
      DO JLEV=1,NLEV
        READ(I_IN) LEV, LVAR, (ZSPT(JN,JLEV), JN=1,NSH2)
      END DO   
      DO JLEV=1,NLEV
        READ(I_IN) LEV, LVAR, (ZSPQ(JN,JLEV), JN=1,NSH2)
      END DO   
      READ(I_IN) LEV, LVAR, (ZSPP0(JN), JN=1,NSH2)
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------


c======================================================================
      SUBROUTINE READ_SV_GRIB (IOUPR,I_IN,NSH2,NLEV,NBYTES,LDEBU,
     2                         ZSPVOR,ZSPDIV,ZSPT,ZSPQ,ZSPP0)
c======================================================================
C        Read the eigenvectors computed by IFS-LANCZOS
C----------------------------------------------------------------------
      INTEGER KSEC0(2),KSEC1(512),KSEC2(512),KSEC3(2),KSEC4(512)
      INTEGER IGRIB(NSH2)
C
      REAL PSEC2(512),PSEC3(2),ZFPDAT(NSH2)
C
      REAL ZSPVOR(NSH2,NLEV)
     2    ,ZSPDIV(NSH2,NLEV)
     3    ,ZSPT(NSH2,NLEV)
     4    ,ZSPQ(NSH2,NLEV)
     5    ,ZSPP0(NSH2)
C
      LOGICAL LDEBU
C----------------------------------------------------------------------
C
C     1. Read 1 full field (SV)
C
      NSPVOR=0
      NSPDIV=0
      NSPT=0
      NSPQ=0
      NSPP0=0
C
      NFIELD=4*NLEV+1
      IF(LDEBU) WRITE(IOUPR,'('' >> Sub READ_SV_GRIB: NFIELD='',I5)')
     2             NFIELD
C
      DO JFIELD=1,NFIELD
        IF(LDEBU) WRITE(IOUPR,'('' >> Sub READ_SV_GRIB: read JFIELD='',
     2                 I5)') JFIELD
        CALL PBGRIB (I_IN,IGRIB,NSH2*NBYTES,KSIZE,KRET)
        IF(KRET.EQ.0) THEN
          IF(LDEBU) CALL GRSVCK(0)
          KRET=0
          CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,
     2                ZFPDAT,NSH2,IGRIB,NSH2,IWORD,'D',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            CALL SETRCD(1)
            STOP 'GRIBEX decoding ERROR'
          ENDIF
C
C     - identify singular vector number KSEC1(42), ritz value KSEC1(54-55),
C       number of SVs contained in the file KSEC1(44), parameter
C       KSEC1(6), and level KSEC1(8)
C
          NPARAM=KSEC1(6)
          NLEVEL=KSEC1(8)
          IF(JFIELD.EQ.1) THEN
            NSINV=KSEC1(42)
            MAXSV=KSEC1(44)
            EVAL=KSEC1(55)*EXP( LOG(10.)*KSEC1(54) )
            IF(LDEBU) WRITE(IOUPR,'('' >> Sub READ_SV_GRIB: MAXSV'',
     2       '',NSINV,RITZ='',2(1X,I5),1X,E12.5)') MAXSV,NSINV,EVAL
          ELSE
C
C     - check that all NFIELD refer to the same SVs
C
            IF(KSEC1(42).NE.NSINV) THEN
           WRITE(IOUPR,'(''>> Sub READ_SV_GRIB: ERROR - wrong SV''
     2        '' index - NPARAM,NLEVEL='',2(1X,I5),
     3        '' - NSINV,KSEC1(42)='',2(1X,I5))')
     4        NPARAM,NLEVEL,NSINV,KSEC1(42)
              CALL SETRCD(1)
              STOP 'ERROR: wrong SV index'
            ENDIF
          ENDIF
          IF(LDEBU) WRITE(IOUPR,'('' >> Sub READ_SV_GRIB: found'',
     2        '' NPARAM'',I5,'' - NLEVEL='',I5)') NPARAM,NLEVEL
          IF(NPARAM.EQ.138) THEN
            NSPVOR=NSPVOR+1
            DO JSH=1,NSH2
              ZSPVOR(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.155) THEN
            NSPDIV=NSPDIV+1
            DO JSH=1,NSH2
              ZSPDIV(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.130) THEN
            NSPT=NSPT+1
            DO JSH=1,NSH2
              ZSPT(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.152) THEN
            NSPP0=NSPP0+1
            DO JSH=1,NSH2
              ZSPP0(JSH)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.133) THEN
            NSPQ=NSPQ+1
            DO JSH=1,NSH2
              ZSPQ(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSE
            WRITE(IOUPR,'('' Sub READ_SV_GRIB: ERROR - '',
     2                    '' param or level not expected'')')
            CALL SETRCD(1)
            STOP 'ERROR: parameter not expected'
          ENDIF
        ELSE
          WRITE(IOUPR,'('' >> Sub READ_SV_GRIB: PBGRIB ERROR - '',
     2                  '' JFIELD'',I5)') JFIELD
          WRITE(IOUPR,'(''   KRET NE 0 - KRET='',I9)') KRET
          CALL SETRCD(1)
          STOP 'PBGRIB ERROR'
        ENDIF
      ENDDO
C
C     - check that all expected variables and levels have been read
C
      IF( (NSPVOR.NE.NLEV).OR.(NSPDIV.NE.NLEV).OR.
     2    (NSPT.NE.NLEV).OR.(NSPP0.NE.1).OR.(NSPQ.NE.NLEV) ) THEN
        WRITE(IOUPR,'(''  >> Sub READ_SV_GRIB: ERROR - something''
     2  '' is missing-NSPVOR,NSPDIV,NSPT,NSPP0,NSPQ='',5(1X,I5))')
     3  NSPVOR,NSPDIV,NSPT,NSPP0,NSPQ
        CALL SETRCD(1)
        STOP 'ERROR: something is missing'
      ENDIF
C----------------------------------------------------------------------
 9915 FORMAT(' >> Sub READ_SV_GRIB: GRIBEX ERROR - KRET=',I5)
C----------------------------------------------------------------------
      RETURN
      END
c----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE ROTATE (NSV,NPERT,NDEG,
     2                   COEFF1,COEFF2,SPIN1,SPIN2,SPOUT)
C
C======================================================================
C     Rotate the perturbations
C----------------------------------------------------------------------
      REAL COEFF1(NSV,NPERT), COEFF2(NSV,NPERT)
      REAL SPIN1(NDEG,NSV), SPIN2(NDEG,NSV), SPOUT(NDEG,NPERT)
C----------------------------------------------------------------------
C
C     1. Initialization of the output matrix
C
      DO JPERT=1,NPERT
        DO JDEG=1,NDEG
          SPOUT(JDEG,JPERT)=0.
        END DO
      END DO
C
C     2. Rotate the perturbations
C
      DO JPERT=1,NPERT
        DO JSV=1,NSV
          C1=COEFF1(JSV,JPERT)
          C2=COEFF2(JSV,JPERT)
          DO JDEG=1,NDEG
            SPOUT(JDEG,JPERT)=SPOUT(JDEG,JPERT)+
     2                        C1*SPIN1(JDEG,JSV)+C2*SPIN2(JDEG,JSV)
          END DO    
        END DO    
      END DO   
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------
C======================================================================


!------------------------------------------------------
      SUBROUTINE MATPRT (A,NA,MA,N1,M1,COMMENT,LUNIT)
!------------------------------------------------------

!--- to print a real matrix, or an upper left section of it

!--- original M. Ehrendorfer 1990
!    modified 1/1/98

!--- routines called: none. 

      REAL A (NA,MA)
      INTEGER LUNIT
      CHARACTER*(*) COMMENT

      WRITE (LUNIT,'(/2X,A)') COMMENT
      DO I = 1 , N1
      WRITE (LUNIT,100) I , ( A (I,J) , J = 1 , M1 )
      ENDDO
100   FORMAT ( 2X,I5,5(1PE13.5) / 200 ( 7X,5(1PE13.5)/ ) )

      RETURN
      END SUBROUTINE MATPRT




!--------------------------------
      SUBROUTINE RNDVEC (x,n,a,b)
!--------------------------------

!--- fill the vector x with normal random numbers:
!    mean a and standard deviation b.

!--- before calling this routine, an initializing 
!    call to g05cbf (setting the seed) should
!    be carried out.  

!--- original: Martin Ehrendorfer, 11/16/97

!--- routines called: g05ddf from NAG

      real x (n)
      do k = 1 , n  
         x (k) = g05ddf (a,b)
      enddo

      return
      END SUBROUTINE RNDVEC
