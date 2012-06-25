SUBROUTINE SURAND2(KSTEP)

#ifdef DOC

!**** *SURAND2*  - Initialize stochastic physic parameters - part 2

!     Purpose.
!     --------
!           Compute random numbers

!**   Interface.
!     ----------
!        *CALL* *SURAND2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON STOPH_MIX

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R Buizza and L Isaksen - ECMWF - 

!     Modifications.
!     --------------
!        Original : 97-11-20
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        J.Berner 06-08-11 added cellular automaton backscatter and 
!                          spectral AR backscatter update
!        G. Shutts 09-03-4 spectral backscatter update
!        M. Steinheimer 09-03-05 added option RVP
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST ,ONLY : RPI

USE STOPH_MIX , ONLY : LSTOPH, ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV, RSTOPHT, RSTOPHQ, & 
 &  LSTOPH_CASBS, RSTOPHCA, ADLATSTOPH_CA, ADLONSTOPH_CA, MCELL, RWGHT, & 
 &  LSTOPH_SPBS,SPSTREAM, SPG_AMP, ALPHA_STO, NFRSTOPH, LSTOPH_JBCOR, &
 &  SQRTCORR, LSTOPH_UNIFORM, LSTOPH_UNCORR, &
 &  LSTOPH_RVP, GAMMA_DISTRIBUTION, NIMRAN, NRVP_GAMMA, RVP_MULMIN, RVP_MULMAX, &
 & RVP_MULEXP, RVP_MULNSMAX, &
 & LSTOPH_TAPER, TAPER_SIGMATOP, TAPER_SIGMABOT, TAPER0, TAPER1, &
 & TAPER2, TAPER3, LSTOPH_INI
USE YOMGC    , ONLY : GELAM     , GELAT
USE YOMGEM   , ONLY : NGPTOT, VAF, VBF, VP00
USE RANDOM_NUMBERS_MIX

USE YOMRANDOM_STREAMS, ONLY  : YD_RANDOM_STREAM_STOCHPHYS, YD_RANDOM_STREAM_STOCHPHYS_SPBS, &
                             & YD_RANDOM_STREAM_STOCHPHYS_RVP

!    ------- more variables for spectral backscatter

USE YOMDIM    ,ONLY : NSMAX, NSPEC2, NSPEC2G, NFLEVL, NUMP, NFLEVG
USE YOMLAP    ,ONLY : NASM0    , MYMS 
USE YOMLUN    ,ONLY : NULOUT
USE YOMMP     ,ONLY : MYLEVS
USE YOMMPG    ,ONLY : NDIM0G ! NDIM0G    : Defines partitioning of global spectral fields among PEs



IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP

REAL(KIND=JPRB), ALLOCATABLE :: ZGLPTSU(:,:), ZGLPTSV(:,:), ZGLPTST(:,:),ZGLPTSQ(:,:)
REAL(KIND=JPRB) :: Z, ZCONV, ZEPS, ZLAT, ZLON, ZRAND_NOS_RE, ZRAND_NOS_IM
INTEGER(KIND=JPIM) :: ILATBOX, ILONBOX, JROF, J, IIP, JJP, JGL

!     ----------------variables for spectral backscatter

INTEGER(KIND=JPIM) :: ILEV, IM, IN, JMLOC, JN, IJSE, ILEVG, ILEVGPTR
INTEGER(KIND=JPIM) :: INDSP2G_RE_RAN, INDSP2G_IM_RAN

REAL(KIND=JPRB), ALLOCATABLE :: ZRAND_NOS(:)  ! Either one or NFLEVG global spectral field of random numbers, 
!                                               dependent on LSTOPH_UNCORR

REAL(KIND=JPRB), ALLOCATABLE :: ZRAND_RVP(:,:)  ! Random vertical profile, used if LSTOPH_RVP == .true.

!     ----------------variables for random vertical profile
REAL(KIND=JPRB), ALLOCATABLE :: ZSIGN(:), ZR(:)
REAL(KIND=JPRB)    :: ZPHI, ZABS
INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZMUL
REAL(KIND=JPRB) :: ZSIGMA, ZFACT
REAL(KIND=JPRB) :: ZFACT0
REAL(KIND=JPRB) :: ZSTDEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "updcelaut.intfb.h"

IF (LHOOK) CALL DR_HOOK('SURAND2',0,ZHOOK_HANDLE)
ZCONV = 45._JPRB/ATAN(1.0_JPRB)
ZEPS  = 1000._JPRB*TINY(Z)



IF (LSTOPH .AND. MOD(KSTEP,NFRSTOPH) == 0) THEN

!     --------------------------------------------------
!*    1.  STOCHASTIC DIABATIC TENDENCIES
!     --------------------------------------------------

!     A random number r, 0<=r<1, is generated for each box with
!     dimension ADLONSTOPH,ADLATSTOPH, and then used for all the
!     grid points inside that box.

!*    1.  Generate random numbers for stochastic physics
!     --------------------------------------------------
!     1.1 A random number is generated for each box

ALLOCATE(ZGLPTSU(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))
ALLOCATE(ZGLPTSV(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))
ALLOCATE(ZGLPTST(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))
ALLOCATE(ZGLPTSQ(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))

DO J=1,NINT(180._JPRB/ADLATSTOPH)
  CALL UNIFORM_DISTRIBUTION (ZGLPTSU(:,J),YD_RANDOM_STREAM_STOCHPHYS)
  CALL UNIFORM_DISTRIBUTION (ZGLPTSV(:,J),YD_RANDOM_STREAM_STOCHPHYS)
  CALL UNIFORM_DISTRIBUTION (ZGLPTST(:,J),YD_RANDOM_STREAM_STOCHPHYS)
  CALL UNIFORM_DISTRIBUTION (ZGLPTSQ(:,J),YD_RANDOM_STREAM_STOCHPHYS)
ENDDO

!     1.2 A random number is defined for each grid point, so that
!         grid points inside the same box have the same random number

CALL GSTATS(1412,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JROF,ZLON,ZLAT,ILATBOX,ILONBOX)
DO JROF=1,NGPTOT
  ZLON=GELAM(JROF)*ZCONV
  ZLAT=GELAT(JROF)*ZCONV

  ILATBOX=INT((90._JPRB-ZLAT)/(ADLATSTOPH+ZEPS))+1
  ILONBOX=INT(ZLON/(ADLONSTOPH+ZEPS))+1

  RSTOPHU(JROF)=ZGLPTSU(ILONBOX,ILATBOX)
  RSTOPHV(JROF)=ZGLPTSV(ILONBOX,ILATBOX)
  RSTOPHT(JROF)=ZGLPTST(ILONBOX,ILATBOX)
  RSTOPHQ(JROF)=ZGLPTSQ(ILONBOX,ILATBOX)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1412,1)

DEALLOCATE(ZGLPTSU, ZGLPTSV, ZGLPTST, ZGLPTSQ)

ENDIF


IF (LSTOPH_CASBS) THEN

!     ------------------------
!*    2.0 CASBS
!     ------------------------

!     2.1 UPDATE CELLULAR AUTOMATON  
!     -----------------------------------------------

  IIP= NINT(360._JPRB/ADLONSTOPH_CA)
  JJP= NINT(180._JPRB/ADLATSTOPH_CA)

  CALL UPDCELAUT(MCELL,RWGHT,IIP,JJP)

!     2.2 generate smooth pattern from CA (on Gaussian grid)
!     -----------------------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JROF,ZLON,ZLAT,ILATBOX,ILONBOX)
  DO JROF=1,NGPTOT
     ZLON=GELAM(JROF)*ZCONV
     ZLAT=GELAT(JROF)*ZCONV
     ILATBOX=INT((90._JPRB-ZLAT)/(ADLATSTOPH_CA+ZEPS))+1
     ILONBOX=INT(ZLON/(ADLONSTOPH_CA+ZEPS))+1
     RSTOPHCA(JROF)= RWGHT(ILONBOX,ILATBOX)*COS(GELAT(JROF))
  ENDDO
!$OMP END PARALLEL DO

ENDIF

IF (LSTOPH_SPBS) THEN

!     ------------------------
!*    3.0 SPECTRAL BACKSCATTER
!     ------------------------

  IF (.NOT.LSTOPH_JBCOR.AND..NOT.LSTOPH_UNCORR) THEN
    ! Same random number is used for all vertical levels (fully correlated)
    ALLOCATE(ZRAND_NOS(NSPEC2G))
  ELSE
    ! Different random numbers used for each vertical level (uncorrelated)
    ! Jb-style correlations may be introduced by setting LSTOPH_JBCOR=.T.
    ALLOCATE(ZRAND_NOS(NFLEVG*NSPEC2G))
  ENDIF


  !     3.1 UPDATE MARKOV CHAIN OF SPECTRAL WAVENUMBERS
  !     -----------------------------------------------
  IF (LSTOPH_UNIFORM) THEN
    CALL UNIFORM_DISTRIBUTION(ZRAND_NOS,YD_RANDOM_STREAM_STOCHPHYS_SPBS)
  ELSE
    CALL GAUSSIAN_DISTRIBUTION(ZRAND_NOS,YD_RANDOM_STREAM_STOCHPHYS_SPBS)
    ! Change standard deviation of Gaussian distribution to be similar to
    ! standard deviation for a uniform distribution (st.dev=sqrt(1/12.))
    ZSTDEV=SQRT(1./12.)
    IF (KSTEP == 0)  &
     & WRITE(NULOUT,*) ' Standard deviation for Gaussian random distribution: ',ZSTDEV
    ZRAND_NOS(:)=ZSTDEV*ZRAND_NOS(:)
  ENDIF

  !     3.1.1 Random vertical profiles
  !     -----------------------------------------------
  IF (LSTOPH_RVP) THEN
    ALLOCATE(ZRAND_RVP(NFLEVG,NSPEC2))
    ALLOCATE(ZR(NFLEVG),ZSIGN(NFLEVG))


!!! this OMP-parallelization causes different random numbers for identical runs -> unknown problem !!!
!#!$OMP  PARALLEL DO SCHEDULE(STATIC) & 
!#!$OMP& PRIVATE(JN,JI,ZRAND_NOS_RE,ZRAND_NOS_IM,ZPHI,ZABS,ZR,INDSP2G_RE_RAN,INDSP2G_IM_RAN)
    DO JMLOC=1,NUMP !Number of spectral waves handled by this processor
      IM=MYMS(JMLOC) !actual wave numbers handled by this processor (confiremd: goes from 1-NSMAX)
      DO JN=IM,NSMAX
        IJSE=NASM0(IM)+2*(JN-IM)                 ! NASM0(0:NSMAX)  : address in a spectral array of (m, n=m)

        INDSP2G_RE_RAN = NIMRAN(IM)+(JN-IM)*2    ! index of real part in a sorted global spectral array of (m, n=m)
        INDSP2G_IM_RAN = NIMRAN(IM)+(JN-IM)*2+1  ! index of imaginary part in a sorted global spectral array of (m, n=m)

        ZMUL=RVP_MULMIN+(1.*JN)**RVP_MULEXP/((1.*RVP_MULNSMAX)**RVP_MULEXP)*(RVP_MULMAX-RVP_MULMIN)
        ZMUL=MIN(ZMUL,RVP_MULMAX)

        ZRAND_NOS_RE=ZRAND_NOS(INDSP2G_RE_RAN)
        ZRAND_NOS_IM=ZRAND_NOS(INDSP2G_IM_RAN)

        IF (LSTOPH_UNIFORM) THEN
          ZRAND_NOS_RE=ZRAND_NOS_RE-0.5
          ZRAND_NOS_IM=ZRAND_NOS_IM-0.5
        ENDIF

        IF (ZRAND_NOS_IM == 0._JPRB .AND. ZRAND_NOS_RE == 0._JPRB) THEN
           ZPHI=0._JPRB
        ELSE
           ZPHI=ATAN2(ZRAND_NOS_IM,ZRAND_NOS_RE)
        ENDIF
        ZABS=(ZRAND_NOS_RE**2+ZRAND_NOS_IM**2)**0.5

        !create random numbers
        CALL UNIFORM_DISTRIBUTION(ZSIGN,YD_RANDOM_STREAM_STOCHPHYS_RVP(INDSP2G_IM_RAN))

        CALL GAMMA_DISTRIBUTION(ZR,NRVP_GAMMA,YD_RANDOM_STREAM_STOCHPHYS_RVP(INDSP2G_RE_RAN))

        JI=NFLEVG
        do while (JI >= 1_JPIM)

         !scale random number
          IF (ZSIGN(JI) >= 0.5) THEN
             ZSIGN(JI)=-1.
          ELSE
             ZSIGN(JI)=1.
          ENDIF
          ZR(JI)=(ZR(JI)-(NRVP_GAMMA-1))*ZSIGN(JI)
          ZPHI=ZPHI+ZMUL*RPI*ZR(JI)

          ZRAND_RVP(JI,IJSE)=ZABS*COS(ZPHI) !/ZRAND_NOS_RE
          ZRAND_RVP(JI,IJSE+1)=ZABS*SIN(ZPHI) !/ZRAND_NOS_IM

          JI=JI-1
        ENDDO
      ENDDO
    ENDDO
!#!$OMP END PARALLEL DO
  ENDIF


!$OMP  PARALLEL DO SCHEDULE(STATIC) &
!$OMP& PRIVATE(ILEV,ILEVG,ILEVGPTR,JMLOC,IM,JN,IJSE) &
!$OMP& PRIVATE(ZRAND_NOS_RE,ZRAND_NOS_IM,JGL,INDSP2G_RE_RAN,INDSP2G_IM_RAN) &
!$OMP& PRIVATE(ZFACT,ZSIGMA)
  DO ILEV=1,NFLEVL
    ILEVG=MYLEVS(ILEV)   ! To assure perturbations are reproducible if NFLEVL is changed
    ILEVGPTR=(ILEVG-1)*NSPEC2G
    DO JMLOC=1,NUMP !Number of spectral waves handled by this processor
      IM=MYMS(JMLOC) !actual wave numbers handled by this processor (confiremd: goes from 1-NSMAX)
      DO JN=IM,NSMAX
        IJSE=NASM0(IM)+2*(JN-IM) ! NASM0(0:NSMAX)  : address in a spectral array of (m, n=m)

        INDSP2G_RE_RAN = NIMRAN(IM)+(JN-IM)*2    ! index of real part in a sorted global spectral array of (m, n=m)
        INDSP2G_IM_RAN = NIMRAN(IM)+(JN-IM)*2+1  ! index of imaginary part in a sorted global spectral array of (m, n=m)

        ZRAND_NOS_RE=0.0
        ZRAND_NOS_IM=0.0
        IF (LSTOPH_UNCORR) THEN
          ZRAND_NOS_RE=ZRAND_NOS(ILEVGPTR+INDSP2G_RE_RAN)
          ZRAND_NOS_IM=ZRAND_NOS(ILEVGPTR+INDSP2G_IM_RAN)
        ELSEIF (LSTOPH_JBCOR) THEN
          DO JGL=1,ILEVG
            ZRAND_NOS_RE=ZRAND_NOS_RE+ZRAND_NOS((JGL-1)*NSPEC2G+INDSP2G_RE_RAN)* &
               & SQRTCORR(JGL,ILEVG)

            ZRAND_NOS_IM=ZRAND_NOS_IM+ZRAND_NOS((JGL-1)*NSPEC2G+INDSP2G_IM_RAN)* &
               & SQRTCORR(JGL,ILEVG)
          ENDDO
        ELSEIF (LSTOPH_RVP) THEN
            ZRAND_NOS_RE=ZRAND_RVP(ILEVG,IJSE)
            ZRAND_NOS_IM=ZRAND_RVP(ILEVG,IJSE+1)
        ELSE
            ZRAND_NOS_RE=ZRAND_NOS(INDSP2G_RE_RAN)
            ZRAND_NOS_IM=ZRAND_NOS(INDSP2G_IM_RAN)
        ENDIF
        IF (LSTOPH_UNIFORM.and.(.not.LSTOPH_RVP)) THEN  
          ! it has to be verified if using LSTOPH_JBCOR is "compatible" with using LSTOPH_UNIFORM 
          ! i.e. if the current implementation is doing what is expected for both set to true
          ZRAND_NOS_RE=ZRAND_NOS_RE-0.5
          ZRAND_NOS_IM=ZRAND_NOS_IM-0.5
        ENDIF

        ZFACT=1._JPRB
        IF (LSTOPH_TAPER) THEN
         !
         !tapering of stream function forcing in the PBL
         !
           ZSIGMA=VAF(ILEVG)/VP00+VBF(ILEVG)
           IF (ZSIGMA > TAPER_SIGMABOT) THEN
           !
           !   below transition layer
           !
              ZFACT =0._JPRB
           ELSE
             IF (ZSIGMA > TAPER_SIGMATOP) THEN
             !
             !   in transition layer
             !
                ZFACT= ((TAPER3*ZSIGMA+TAPER2)*ZSIGMA+TAPER1)*ZSIGMA+TAPER0
             ENDIF
           ENDIF
        ENDIF


        IF (KSTEP == 0 .AND. LSTOPH_INI) THEN
         !
         !initialization of Markov Chain
         !
!           WRITE(NULOUT,*) ' Initializing Markov Chain '
           ZFACT0=1._JPRB / SQRT( 1._JPRB -(1._JPRB-ALPHA_STO(JN))*(1._JPRB-ALPHA_STO(JN)) )
           ZRAND_NOS_RE=ZFACT0*ZRAND_NOS_RE
           ZRAND_NOS_IM=ZFACT0*ZRAND_NOS_IM
        ENDIF

        SPSTREAM(ILEV,IJSE)  = ((1._JPRB-ALPHA_STO(JN))*SPSTREAM(ILEV,IJSE)  + &
          &                    SPG_AMP(JN)*ZRAND_NOS_RE)*ZFACT
        SPSTREAM(ILEV,IJSE+1)= ((1._JPRB-ALPHA_STO(JN))*SPSTREAM(ILEV,IJSE+1) + &
          &                    SPG_AMP(JN)*ZRAND_NOS_IM)*ZFACT

!!  using same random numbers for velocity potential 
!   for divergence forcing
!        SPVELPOT(ILEV,IJSE)  = (1._JPRB-ALPHA_STO(JN))*SPVELPOT(ILEV,IJSE)  + &
!            &                    SPG_AMP(JN)*ZRAND_NOS_RE
!        SPVELPOT(ILEV,IJSE+1)= (1._JPRB-ALPHA_STO(JN))*SPVELPOT(ILEV,IJSE+1) + &
!            &                    SPG_AMP(JN)*ZRAND_NOS_IM

        !ELSE
        !  SPSTREAM(ILEV,IJSE)=0.0
        !  SPSTREAM(ILEV,IJSE+1)=0.0
        !ENDIF
        IF (IM==0) THEN
          SPSTREAM(ILEV,IJSE+1)=0 ! set imginary part of M=0 to zero
        ENDIF
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  DEALLOCATE(ZRAND_NOS)
  IF (LSTOPH_RVP) THEN
    DEALLOCATE(ZRAND_RVP,ZR,ZSIGN)
  ENDIF

  LSTOPH_INI=.FALSE.    !set to false to avoid multiple initialization
                        !(surand2 is called more than once for KSTEP == 0)

ENDIF


IF (LHOOK) CALL DR_HOOK('SURAND2',1,ZHOOK_HANDLE)
END SUBROUTINE SURAND2
