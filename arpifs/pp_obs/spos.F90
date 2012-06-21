SUBROUTINE SPOS(KM,KSTA,KEND)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMAFN   , ONLY : TFP_Z    ,TFP_T    ,TFP_HU   ,TFP_MSL
USE YOMDIM   , ONLY : NSMAX    ,NPMAX    ,NCMAX    ,NUMP
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP    ,SPDFP
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
USE YOMFP4   , ONLY : NSPAFP   ,NSPBFP   ,NSPDFP   ,NGT0FPB  ,NGT03FP
USE PTRFP4   , ONLY : NFLDAFP
USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,RFPMAT   ,NFPWID   ,&
            &RFPEPS   ,RFPBEL   ,RFPBEG   ,RFPBET   ,RFPBEP   ,&
            &RFPBEH   ,LFPFIL   ,LFPBEL   ,LFPBEG   ,LFPBET   ,&
            &LFPBEP   ,LFPBEH

#ifdef DOC

!**** *SPOS*  - SPECTRAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        To modify the post-processed fields in the spectral space :
!        -Overtruncation of each field if required
!        -Horizontal filter for each derivative

!**   INTERFACE.
!     ----------
!       *CALL* *SPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!          INPUT:
!           KM       : zonal wave number
!                      used only if LMESSP=.F.; LFPFIL=.T.; NSMAX < NCMAX
!           KSTA     : first spectral coefficient processed
!           KEND     : last spectral coefficient processed

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS.

!     EXTERNALS.
!     ----------
!        Calls MXMAOP.
!        Is called by SPCM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 97-06-09 K. YESSAD  - A-parallelisation, F90 rewriting.
!        R. El Khatib : 00-08-18 derived types
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY:
INTEGER_M,INTENT(IN) :: KM,KSTA,KEND

!     LOCAL:
!     II    : =1 if KM=0 ; =2 if not
!     ZSPD  : ALL input derivatives for the working wavenumber
!     ZSPD  : ALL output derivatives of ONE subdomain for the working wavenumber
!     ZSPB  : output derivatives for ONE field for the working wavenumber
!     IDIM  : first dimension of ZSPD, ZSPB
!     ISM   : start adress of matrix in RFPMAT

REAL_B,ALLOCATABLE :: ZSPD(:,:,:)
REAL_B,ALLOCATABLE :: ZSPB(:,:,:)
REAL_B :: ZPFIL(0:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM, II, IM, IN, INUMPCAL, ISE, ISM, JDOM,&
             &JF, JFLD, JMLOC, JN, JSE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBEL

!     LOCAL REAL SCALARS
REAL_B :: ZB, ZK


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS FOR ALL ZONAL WAVE NUMBERS.
!              -------------------------------------------------------

IF (LMESSP) THEN
  INUMPCAL=NUMP
ELSE
  INUMPCAL=1
ENDIF

!     ------------------------------------------------------------------

!*       2.    FILTERING OF DERIVATIVES.
!              -------------------------

IF (NSPDFP > 0.AND.CFPFMT /= 'MODEL') THEN

  IF (LFPFIL) THEN

!*       2.1   FILTER.

    IF (NSMAX < NCMAX) THEN

!*            2.1.1   CASE NSMAX < NCMAX.

      DO JMLOC=1,INUMPCAL

        IF (LMESSP) THEN
          IM=MYMS(JMLOC)
        ELSE
          IM=KM
        ENDIF

!*            2.1.1.1 INPUT MEMORY TRANSFER

        II=1+MIN(1,IABS(IM))
        ISM= (NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6 &
         &-(NSMAX+1-IM)*(NSMAX+2-IM)*(2*NSMAX+3-2*IM)/6
        IDIM=2*((NSMAX+1-IM)/2)+1
        ALLOCATE(ZSPD(IDIM,NSPDFP,2))
        ALLOCATE(ZSPB(IDIM,NSPDFP,2))

        DO JFLD=1,NSPDFP
          DO JN=IM,NSMAX
            ISE=NASM0(IM)+2*(JN-IM)
            ZSPD(JN+1-IM,JFLD,1)=SPDFP(JFLD,ISE  )
            ZSPD(JN+1-IM,JFLD,2)=SPDFP(JFLD,ISE+1)
          ENDDO
        ENDDO

!*             2.1.1.2 HORIZONTAL FILTER THEN OUTPUT MEMORY TRANSFER

        DO JDOM=1,NFPDOM
          IF (NFMAX(JDOM) < NCMAX) THEN
            CALL MXMAOP(RFPMAT(ISM+1,JDOM),1,NSMAX+1-IM,&
             &ZSPD,1,IDIM,ZSPB,1,IDIM,&
             &NSMAX+1-IM,NSMAX+1-IM,II*NSPDFP)
            DO JFLD=1,NSPDFP
              DO JN=IM,NSMAX
                ISE=NASM0(IM)+2*(JN-IM)
                SPBFP((JFLD-1)*NFPDOM+JDOM,ISE  )=ZSPB(JN+1-IM,JFLD,1)
                SPBFP((JFLD-1)*NFPDOM+JDOM,ISE+1)=ZSPB(JN+1-IM,JFLD,2)
              ENDDO
            ENDDO
          ELSE
            DO JF=1,NSPDFP
              DO JN=IM,NSMAX
                ISE=NASM0(IM)+2*(JN-IM)
                SPBFP((JF-1)*NFPDOM+JDOM,ISE  )=SPDFP(JF,ISE  )
                SPBFP((JF-1)*NFPDOM+JDOM,ISE+1)=SPDFP(JF,ISE+1)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

        DEALLOCATE(ZSPD)
        DEALLOCATE(ZSPB)

      ENDDO

    ELSE

!*            2.1.2   CASE NSMAX = NCMAX.

      DO JDOM=1,NFPDOM
        IF (NFMAX(JDOM) < NSMAX) THEN
          DO JF=1,NSPDFP
            DO JSE=KSTA,KEND
              IN=NVALUE(JSE)
              SPBFP((JF-1)*NFPDOM+JDOM,JSE  )=SPDFP(JF,JSE  )*RFPFIL(IN,JDOM)
            ENDDO
          ENDDO
        ELSE
          DO JF=1,NSPDFP
            DO JSE=KSTA,KEND
              SPBFP((JF-1)*NFPDOM+JDOM,JSE  )=SPDFP(JF,JSE  )
            ENDDO
          ENDDO
        ENDIF
      ENDDO

    ENDIF

  ELSE

!*       2.2   NO FILTER.

    DO JDOM=1,NFPDOM
      DO JF=1,NSPDFP
        DO JSE=KSTA,KEND
          SPBFP((JF-1)*NFPDOM+JDOM,JSE  )=SPDFP(JF,JSE  )
        ENDDO
      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    BELL-SHAPED FILTER.
!              -------------------

DO JFLD=1,NSPAFP
  IF (JFLD <= NSPAFP-(NGT0FPB-NGT03FP)) THEN
    IF (NFLDAFP(JFLD) == TFP_Z%ICOD) THEN
      LLBEL=LFPBEG
      IF (LFPBEG) ZB=-_HALF_*RFPBEG/REAL(NSMAX**2,JPRB)
    ELSEIF (NFLDAFP(JFLD) == TFP_T%ICOD) THEN
      LLBEL=LFPBET
      IF (LFPBET) ZB=-_HALF_*RFPBET/REAL(NSMAX**2,JPRB)
    ELSEIF (NFLDAFP(JFLD) == TFP_HU%ICOD) THEN
      LLBEL=LFPBEH
      IF (LFPBEH) ZB=-_HALF_*RFPBEH/REAL(NSMAX**2,JPRB)
    ELSE
      LLBEL=LFPBEL
      IF (LFPBEL) ZB=-_HALF_*RFPBEL/REAL(NSMAX**2,JPRB)
    ENDIF
  ELSE
    IF (NFLDAFP(JFLD) == TFP_MSL%ICOD) THEN
      LLBEL=LFPBEP
      IF (LFPBEP) ZB=-_HALF_*RFPBEP/REAL(NSMAX**2,JPRB)
    ELSE
      LLBEL=LFPBEL
      IF (LFPBEL) ZB=-_HALF_*RFPBEL/REAL(NSMAX**2,JPRB)
    ENDIF
  ENDIF
  IF (LLBEL) THEN
    DO JSE=KSTA,KEND
      IN=NVALUE(JSE)
      SPAFP(JFLD,JSE  )=SPAFP(JFLD,JSE  )*EXP(ZB*REAL(IN,JPRB)*REAL(IN,JPRB))
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       4.    SMOOTHED OVERTRUNCATION OF EACH FIELD.
!              --------------------------------------

IF (NPMAX < NSMAX) THEN

  IF (NSPAFP > 0) THEN
    ZK=LOG((_ONE_-RFPEPS)/RFPEPS)/REAL(NFPWID,JPRB)
    DO JN=0,NSMAX
      ZPFIL(JN)=_HALF_*(_ONE_-TANH(ZK*REAL(JN-NPMAX,JPRB)))
    ENDDO
    DO JFLD=1,NSPAFP
      DO JSE=KSTA,KEND
        IN=NVALUE(JSE)
        SPAFP(JFLD,JSE  )=SPAFP(JFLD,JSE  )*ZPFIL(IN)
      ENDDO
    ENDDO
  ENDIF

  IF (NSPDFP > 0) THEN
    ZK=LOG((_ONE_-RFPEPS)/RFPEPS)/REAL(NFPWID,JPRB)
    DO JN=0,NPMAX
      ZPFIL(JN)=_ONE_
    ENDDO
    DO JN=NPMAX+1,NSMAX
      ZPFIL(JN)=_HALF_*(_ONE_-TANH(ZK*REAL(JN-NPMAX,JPRB)))
    ENDDO
    IF (CFPFMT == 'MODEL') THEN
      DO JFLD=1,NSPBFP
        DO JSE=KSTA,KEND
          IN=NVALUE(JSE)
          SPDFP(JFLD,JSE  )=SPDFP(JFLD,JSE  )*ZPFIL(IN)
        ENDDO
      ENDDO
    ELSE
      DO JFLD=1,NSPBFP
        DO JSE=KSTA,KEND
          IN=NVALUE(JSE)
          SPBFP(JFLD,JSE  )=SPBFP(JFLD,JSE  )*ZPFIL(IN)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPOS
