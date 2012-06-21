SUBROUTINE SPOS


#include "tsmbkind.h"

USE YOMAFN   , ONLY : TFP_Z    ,TFP_T    ,TFP_HU   ,TFP_MSL  ,TFP_KHI  ,&
           &TFP_PSI 
USE YOMDIM   , ONLY : NSMAX    ,NCMAX    ,NUMP     ,NSPEC2
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,RLAPIN
USE YOMFPSP  , ONLY : SPBFP
USE YOMFPDIM , ONLY : NFPSPB   ,NFPSPD
USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,RFPMAT   ,RFPBED   ,&
           &RFPBEG   ,RFPBET   ,RFPBEP   ,RFPBEH   ,LFPBED   ,&
           &LFPBEG   ,LFPBET   ,LFPBEP   ,LFPBEH
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMMP    , ONLY : MYSETV
USE YOMFPC   , ONLY : NFPDOM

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
!    R. El Khatib : 01-04-10 Enable post-processing of filtered spectra + cleaning
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     II    : =1 if IM=0 ; =2 if not
!     ZSPD  : ALL input derivatives for the working wavenumber
!     ZSPD  : ALL output derivatives of ONE subdomain for the working wavenumber
!     ZSPB  : output derivatives for ONE field for the working wavenumber
!     IDIM  : first dimension of ZSPD, ZSPB
!     ISM   : start adress of matrix in RFPMAT

REAL_B,ALLOCATABLE :: ZSPD(:,:,:)
REAL_B,ALLOCATABLE :: ZSPB(:,:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM, II, IM, IN, ISE, ISM, JDOM, JMLOC, JN, JSE, J,&
            &IJ, JL, ISPB, ISPD, JD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBEL, LLDIL, LLPSIKHI, LLTHX

!     LOCAL REAL SCALARS
REAL_B :: ZB, ZN2


!     ------------------------------------------------------------------

!*       1.    COMPUTATIONS FOR NON-DERIVATIVES OR NON-STRETCHED FIELDS
!              --------------------------------------------------------

ISPB=1
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  IF (QFPTYPE%IFIT(IJ) == 1) THEN
    LLPSIKHI=(IJ == TFP_KHI%ICOD .OR. IJ == TFP_PSI%ICOD)
    LLDIL=(QFPTYPE%IDIL(IJ)==1)
    IF (LLDIL) THEN
      LLTHX=(LFPBED .AND. NSMAX==NCMAX)
      LLBEL=.FALSE.
    ELSE
      LLTHX=.FALSE.
      IF (IJ == TFP_Z%ICOD) THEN
        LLBEL=LFPBEG
        IF (LFPBEG) ZB=-_HALF_*RFPBEG/REAL(NSMAX**2,JPRB)
      ELSEIF (IJ == TFP_T%ICOD) THEN
        LLBEL=LFPBET
        IF (LFPBET) ZB=-_HALF_*RFPBET/REAL(NSMAX**2,JPRB)
      ELSEIF (IJ == TFP_HU%ICOD) THEN
        LLBEL=LFPBEH
        IF (LFPBEH) ZB=-_HALF_*RFPBEH/REAL(NSMAX**2,JPRB)
      ELSEIF (IJ == TFP_MSL%ICOD) THEN
        LLBEL=LFPBEP
        IF (LFPBEP) ZB=-_HALF_*RFPBEP/REAL(NSMAX**2,JPRB)
      ELSE
        LLBEL=.FALSE.
      ENDIF
    ENDIF
    DO JL=1,QFPTYPE%ILEV(IJ)
      IF (MYSETV == QFPTYPE%ISET(JL,IJ)) THEN
        DO JDOM=1,QFPTYPE%ISPD(JL,IJ) 

!         1.1 Compute stream function & velocity potential from U & V

          IF (LLPSIKHI) THEN
            DO JSE=1,NSPEC2
              SPBFP(ISPB,JSE) = SPBFP(ISPB,JSE)*RLAPIN(NVALUE(JSE))
            ENDDO
          ENDIF

!         1.2 Spectral filters
  
          IF (LLTHX .AND. NFMAX(JDOM) < NSMAX) THEN
            DO JSE=1,NSPEC2
              IN=NVALUE(JSE)
              SPBFP(ISPB,JSE)=SPBFP(ISPB,JSE)*RFPFIL(IN,JDOM)
            ENDDO
          ENDIF
          IF (LLBEL) THEN
            DO JSE=1,NSPEC2
              IN=NVALUE(JSE)
              ZN2=REAL(IN,JPRB)**2
              SPBFP(ISPB,JSE)=SPBFP(ISPB,JSE)*EXP(ZB*ZN2)
            ENDDO
          ENDIF

          ISPB=ISPB+1
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ENDDO
IF (ISPB-1 /= NFPSPB) CALL ABOR1('SPOS:INTERNAL ERROR IN ISPB')


!*       2.    FILTERING OF DERIVATIVES IN THE STRETCHED MODEL
!              -----------------------------------------------

IF (NFPSPD > 0 .AND. LFPBED .AND. NSMAX < NCMAX) THEN

  DO JMLOC=1,NUMP

    IM=MYMS(JMLOC)

!*            2.1 Allocations

    II=1+MIN(1,IABS(IM))
    ISM= (NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6 &
     &-(NSMAX+1-IM)*(NSMAX+2-IM)*(2*NSMAX+3-2*IM)/6
    IDIM=2*((NSMAX+1-IM)/2)+1
    ALLOCATE(ZSPD(IDIM,NFPSPD,2),ZSPB(IDIM,NFPSPD,2))

!*            2.2 Input memory transfer

    ISPB=1
    ISPD=1
    DO J=1, NFPOSDYN
      IJ=NFPTRDYN(J)
      IF (QFPTYPE%IFIT(IJ)==1) THEN
        DO JL=1,QFPTYPE%ILEV(IJ)
          IF (MYSETV == QFPTYPE%ISET(JL,IJ)) THEN
            IF (QFPTYPE%IDIL(IJ)==1) THEN
              DO JN=IM,NSMAX
                ISE=NASM0(IM)+2*(JN-IM)
                ZSPD(JN+1-IM,ISPD,1)=SPBFP(ISPB,ISE  )
                ZSPD(JN+1-IM,ISPD,2)=SPBFP(ISPB,ISE+1)
              ENDDO
              ISPD=ISPD+1
            ENDIF
            ISPB=ISPB+QFPTYPE%ISPD(JL,IJ)
          ENDIF
        ENDDO 
      ENDIF
    ENDDO
    IF (ISPD-1 /= NFPSPD) CALL ABOR1('SPOS:INTERNAL ERROR IN TRANSFER - ISPD')
    IF (ISPB-1 /= NFPSPB) CALL ABOR1('SPOS:INTERNAL ERROR IN TRANSFER - ISPB')

!*             2.3 Filter then output memory transfer

!       Prevent unitialized values :
    ZSPB(:,:,2)=_ZERO_
    DO JDOM=1,NFPDOM
      IF (NFMAX(JDOM) < NCMAX) THEN
        CALL MXMAOP(RFPMAT(ISM+1,JDOM),1,NSMAX+1-IM,ZSPD,1,IDIM,ZSPB,1,IDIM,&
         &NSMAX+1-IM,NSMAX+1-IM,II*NFPSPD)
        ISPB=1
        ISPD=1
        DO J=1, NFPOSDYN
          IJ=NFPTRDYN(J)
          IF (QFPTYPE%IFIT(IJ)==1) THEN
            DO JL=1,QFPTYPE%ILEV(IJ)
              IF (MYSETV == QFPTYPE%ISET(JL,IJ)) THEN
                IF (QFPTYPE%IDIL(IJ)==1) THEN
                  DO JD=1,QFPTYPE%IDOM(JL,IJ)
                    IF (QFPTYPE%IDMP(JD,JL,IJ) == JDOM) THEN
                      DO JN=IM,NSMAX
                        ISE=NASM0(IM)+2*(JN-IM)
                        SPBFP(ISPB+JD-1,ISE  )=ZSPB(JN+1-IM,ISPD,1)
                        SPBFP(ISPB+JD-1,ISE+1)=ZSPB(JN+1-IM,ISPD,2)
                      ENDDO
                      EXIT
                    ENDIF
                  ENDDO
                  ISPD=ISPD+1
                ENDIF
                ISPB=ISPB+QFPTYPE%ISPD(JL,IJ)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
        IF (ISPD-1 /= NFPSPD) CALL ABOR1('SPOS:INTERNAL ERROR ON ISPD')
        IF (ISPB-1 /= NFPSPB) CALL ABOR1('SPOS:INTERNAL ERROR IN ISPB')
      ENDIF
    ENDDO

!*            2.4 Deallocations

    DEALLOCATE(ZSPD,ZSPB)

  ENDDO

ENDIF


RETURN
END SUBROUTINE SPOS
