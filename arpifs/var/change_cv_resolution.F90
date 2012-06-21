SUBROUTINE CHANGE_CV_RESOLUTION (PCVIN,PCVOUT)


!**** *CHANGE_CV_RESOLUTION* - Change the resolution of the control vector
!                              from NVADIM to NTLMIN and vice versa

!     Purpose.
!     --------
!*           Change the resolution of the control vector
!            from NVADIM to NTLMIN and vice versa


!**   Interface.
!     ----------
!        *CALL* *CHANGE_CV_RESOLUTION (PCVIN,PCVOUT)*


!        Explicit arguments :
!        --------------------
!                           PCVIN   : input control vector
!                           PCVOUT  : output control vector

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Fisher

!     Modifications.
!     --------------
!        Original : 2001-03-09
!        2001-10-03 M. Fisher: bugfix for the case NTLEFRE>NVAFRE and a less
!                              confusing naming convention for local variables.

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D     ,NSMAX
USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV
USE YOMCVA   , ONLY : NVA3D    ,NVA2D    ,NVATOV   ,NVATOVV ,NVADIM ,&
                    & NVAFRE   ,NVAFIE
USE YEMCVA   , ONLY : NVA1D
USE YOMCT0   , ONLY : LELAM
USE YOMLUN   , ONLY : NULOUT
USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLVADIM
USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVINDX,NVATOVOFF
USE YOMVAR   , ONLY : LTOVSCV
USE YOMMP    , ONLY : MYPROC
USE YOMWAVELET, ONLY : LJBWAVELET, N_WAVELET_SCALES, N_WAVELET_CUTOFFS
USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE

TYPE (distributed_vector), INTENT(IN)    :: PCVIN
TYPE (distributed_vector), INTENT(INOUT) :: PCVOUT

REAL_B, ALLOCATABLE :: ZCVIN(:)
LOGICAL :: LLVAIN, LLPAD

INTEGER_M :: ITLRES, IVARES, &
           & JFIE, JLEV, JNM, J, IIN, IOUT, JSCALE, IFRETL, IFREVA, &
           & INPM1VA, INPP1VA, INPM1TL, INPP1TL, INSCALES, IFREMIN, IFREMAX

!     ------------------------------------------------------------------
!*    1.  Check arguments. Set LLVAIN if the input vector length is NVADIM
!         ----------------------------------------------------------------

IF (PCVIN%global_length == NVADIM .AND. &
  & PCVOUT%global_length == NTLVADIM) THEN
  LLVAIN = .TRUE. 
ELSE IF (PCVIN%global_length == NTLVADIM .AND. &
  & PCVOUT%global_length == NVADIM) THEN
  LLVAIN = .FALSE. 
ELSE
  WRITE (NULOUT,*) 'BAD CALL TO CHANGE_CV_RESOLUTION:'
  WRITE (NULOUT,*) 'NVADIM=',NVADIM,' NTLVADIM=',NTLVADIM
  WRITE (NULOUT,*) 'PCVIN%global_length = ',PCVIN%global_length
  WRITE (NULOUT,*) 'PCVOUT%global_length = ',PCVOUT%global_length
  CALL ABOR1 ('BAD CALL TO CHANGE_CV_RESOLUTION')
ENDIF

!*    1.1 Set LLPAD if the output vector needs padding with zeroes
!         --------------------------------------------------------

IF (LLVAIN) THEN
  LLPAD = NTLEFRE>NVAFRE
ELSE
  LLPAD = NVAFRE>NTLEFRE
ENDIF

!     ------------------------------------------------------------------
!*    2.  Gather the input distributed vector
!         -----------------------------------

ALLOCATE (ZCVIN(PCVIN%global_length))
ZCVIN(:) = PCVIN

!     ------------------------------------------------------------------
!*    3.  Copy the vector
!         ---------------

IF (.NOT.LJBWAVELET) THEN
  INSCALES=1
ELSE
  INSCALES=N_WAVELET_SCALES+1
ENDIF

ITLRES=0
IVARES=0
IFRETL=0
IFREVA=0

DO JSCALE=1,INSCALES
  IF (.NOT.LJBWAVELET) THEN
    IFREVA = NVAFRE
    IFRETL = NTLEFRE
  ELSE
    IF (JSCALE == 1) THEN
      INPM1VA = NSMAX
      INPM1TL = NTLMAX
    ELSE
      INPM1VA = N_WAVELET_CUTOFFS(JSCALE-1)
      INPM1TL = MIN(NTLMAX,INPM1VA)
    ENDIF
    IF (JSCALE >= N_WAVELET_SCALES) THEN
      INPP1VA =-1
      INPP1TL =-1
    ELSE
      INPP1VA = N_WAVELET_CUTOFFS(JSCALE+1)
      INPP1TL = MIN(NTLMAX,INPP1VA)
    ENDIF

    IFREVA = (INPM1VA+1)*(INPM1VA+1) - (INPP1VA+1)*(INPP1VA+1)
    IFRETL = (INPM1TL+1)*(INPM1TL+1) - (INPP1TL+1)*(INPP1TL+1)
  ENDIF

  IFREMIN = MIN(IFREVA,IFRETL)
  IFREMAX = MAX(IFREVA,IFRETL)

  DO JFIE=1,NS3D
    IF (NVA3D(JFIE) == 1) THEN
      IF (LLVAIN) THEN
        IIN  = IVARES
        IOUT = ITLRES
      ELSE
        IIN  = ITLRES
        IOUT = IVARES
      ENDIF
      DO JLEV=1,NFLEVG
        IIN  = IIN  +1
        IOUT = IOUT +1
        IF (  IOUT <= PCVOUT%local_end .AND. &
           &  IOUT+(IFREMIN-1)*NFLEVG >= PCVOUT%local_start) THEN
!OCL VCT(LIST)
          DO JNM=1,IFREMIN
            IF (  IOUT+(JNM-1)*NFLEVG >= PCVOUT%local_start .AND. &
                & IOUT+(JNM-1)*NFLEVG <= PCVOUT%local_end) &
              PCVOUT%local(IOUT+(JNM-1)*NFLEVG) = ZCVIN(IIN+(JNM-1)*NFLEVG)
          ENDDO
        ENDIF
        IF (LLPAD .AND. &
            & IOUT+(IFREMIN)*NFLEVG <= PCVOUT%local_end .AND. &
            & IOUT+(IFREMAX-1)*NFLEVG >= PCVOUT%local_start) THEN
!OCL VCT(LIST)
          DO JNM=IFREMIN+1,IFREMAX
            IF (  IOUT+(JNM-1)*NFLEVG >= PCVOUT%local_start .AND. &
                & IOUT+(JNM-1)*NFLEVG <= PCVOUT%local_end) &
              PCVOUT%local(IOUT+(JNM-1)*NFLEVG) = 0.0_JPRB
          ENDDO
        ENDIF
      ENDDO
      ITLRES    = ITLRES +NFLEVG*IFRETL
      IVARES    = IVARES +NFLEVG*IFREVA
    ENDIF
  ENDDO

  DO JFIE=1,NS2D
    IF (NVA2D(JFIE) == 1) THEN
      IF (LLVAIN) THEN
        IIN  = IVARES +1
        IOUT = ITLRES +1
      ELSE
        IIN  = ITLRES +1
        IOUT = IVARES +1
      ENDIF
      IF (  IOUT <= PCVOUT%local_end .AND. &
         &  IOUT+(IFREMIN-1) >= PCVOUT%local_start) THEN
!OCL VCT(LIST)
        DO JNM=1,IFREMIN
          IF (  IOUT+(JNM-1) >= PCVOUT%local_start .AND. &
              & IOUT+(JNM-1) <= PCVOUT%local_end) &
            PCVOUT%local(IOUT+(JNM-1)) = ZCVIN(IIN+(JNM-1))
        ENDDO
      ENDIF
      IF (LLPAD .AND. &
          & IOUT+(IFREMIN) <= PCVOUT%local_end .AND. &
          & IOUT+(IFREMAX-1) >= PCVOUT%local_start) THEN
!OCL VCT(LIST)
        DO JNM=IFREMIN+1,IFREMAX
          IF (  IOUT+(JNM-1) >= PCVOUT%local_start .AND. &
              & IOUT+(JNM-1) <= PCVOUT%local_end) &
            PCVOUT%local(IOUT+(JNM-1)) = 0.0_JPRB
        ENDDO
      ENDIF
      ITLRES    = ITLRES +IFRETL
      IVARES    = IVARES +IFREVA
    ENDIF
  ENDDO
ENDDO

IF (LELAM) THEN
  DO JFIE=1,2
    DO JLEV=1,NFLEVG
      IF(NVA1D(JFIE,JLEV) == 1) THEN
        ITLRES=ITLRES+1
        IVARES=IVARES+1
        IF (LLVAIN) THEN
          IIN=IVARES
          IOUT=ITLRES
        ELSE
          IIN=ITLRES
          IOUT=IVARES
        ENDIF
!OCL VCT(LIST)
        IF (IOUT>=PCVOUT%local_start .AND. IOUT<=PCVOUT%local_end) &
          & PCVOUT%local(IOUT) = ZCVIN(IIN)
      ENDIF
    ENDDO
  ENDDO
ENDIF

IF (LTOVSCV) THEN
  DO JFIE=1,NVATOVV
    IF (LLVAIN) THEN
!OCL VCT(LIST)
      DO J=1,NOBTOVG
        IF (  ITLRES+NVATOVINDX(J) >= PCVOUT%local_start .AND. &
            & ITLRES+NVATOVINDX(J) <= PCVOUT%local_end) &
          PCVOUT%local(ITLRES+NVATOVINDX(J)) = ZCVIN(IVARES+NVATOVINDX(J))
      ENDDO
    ELSE
!OCL VCT(LIST)
      DO J=1,NOBTOVG
        IF (  IVARES+NVATOVINDX(J) >= PCVOUT%local_start .AND. &
            & IVARES+NVATOVINDX(J) <= PCVOUT%local_end) &
          PCVOUT%local(IVARES+NVATOVINDX(J)) = ZCVIN(ITLRES+NVATOVINDX(J))
      ENDDO
    ENDIF
    ITLRES = ITLRES + NOBTOVG
    IVARES = IVARES + NOBTOVG
  ENDDO
ENDIF

IF (ITLRES /= NTLVADIM .OR. IVARES /= NVADIM) THEN
  WRITE(NULOUT,*) 'CHANGE_CV_RESOLUTION ERROR',ITLRES,NTLVADIM,IVARES,NVADIM
  CALL ABOR1('CHANGE_CV_RESOLUTION INDEXING ERROR')
ENDIF

!     ------------------------------------------------------------------

DEALLOCATE (ZCVIN)

RETURN
END SUBROUTINE CHANGE_CV_RESOLUTION
