SUBROUTINE SURAND2(KSTEP)

#ifdef DOC(KSTEP)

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
!        COMMON YOMSTOPH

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
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSTOPH , ONLY : LSTOPH, ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV, RSTOPHT, RSTOPHQ, & 
 &  LSTOPH_CASBS, RSTOPHCA, ADLATSTOPH_CA, ADLONSTOPH_CA, PCELL, PWGHT, & 
 &  LSTOPH_SPBS,SPSTREAM,SPG_AMP,ALPHA, NMINFORC,NMAXFORC, NFRSTOPH

USE YOMGC    , ONLY : GELAM     , GELAT
USE YOMGEM   , ONLY : NGPTOT
USE RANDOM_NUMBERS
USE RANDOM_STREAMS, ONLY  : YD_RANDOM_STREAM_STOCHPHYS, YD_RANDOM_STREAM_STOCHPHYS_SPBS

!    ------- more variables for spectral backscatter

USE YOMDIM    ,ONLY : NSMAX,   NSPEC2G, NFLEVL,   NUMP 
USE YOMLAP   , ONLY : NASM0    , MYMS 
USE YOMMPG   , ONLY : NDIM0G ! NDIM0G    : Defines partitioning of global spectral fields among PEs

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP

REAL(KIND=JPRB), ALLOCATABLE :: ZGLPTSU(:,:), ZGLPTSV(:,:), ZGLPTST(:,:),ZGLPTSQ(:,:)
REAL(KIND=JPRB) :: Z, ZCONV, ZEPS, ZLAT, ZLON
INTEGER(KIND=JPIM) :: ILATBOX, ILONBOX, JROF, J, IIP, JJP 

!     ----------------variables for spectral backscatter

INTEGER(KIND=JPIM) :: ILEV, IM, IN, JMLOC, JN, IJSE, INDSP2G_RE, INDSP2G_IM
REAL(KIND=JPRB), DIMENSION(NSPEC2G) :: ZRAND_NOS ! global spectral field of random numbers 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ca.intfb.h"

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
  CALL CA(PCELL,PWGHT,IIP,JJP)

!     2.2 generate smooth pattern from CA (on Gaussian grid)
!     -----------------------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JROF,ZLON,ZLAT,ILATBOX,ILONBOX)
  DO JROF=1,NGPTOT
     ZLON=GELAM(JROF)*ZCONV
     ZLAT=GELAT(JROF)*ZCONV
     ILATBOX=INT((90._JPRB-ZLAT)/(ADLATSTOPH_CA+ZEPS))+1
     ILONBOX=INT(ZLON/(ADLONSTOPH_CA+ZEPS))+1
     RSTOPHCA(JROF)= PWGHT(ILONBOX,ILATBOX)*COS(GELAT(JROF))
  ENDDO
!$OMP END PARALLEL DO

ENDIF
IF (LSTOPH_SPBS) THEN

!     ------------------------
!*    3.0 SPECTRAL BACKSCATTER
!     ------------------------

!     3.1 UPDATE MARKOV CHAIN OF SPECTRAL WAVENUMBERS
!     -----------------------------------------------

CALL UNIFORM_DISTRIBUTION(ZRAND_NOS,YD_RANDOM_STREAM_STOCHPHYS_SPBS)

DO ILEV=1,NFLEVL
DO JMLOC=1,NUMP !Number of spectral waves handled by this processor
  IM=MYMS(JMLOC) !actual wave numbers handled by this processor (confiremd: goes from 1-NSMAX)
   DO JN=IM,NSMAX
    IJSE=NASM0(IM)+2*(JN-IM) ! NASM0(0:NSMAX)  : address in a spectral array of (m, n=m)
     IF ((JN>=NMINFORC).and.(JN<=NMAXFORC) ) THEN
       INDSP2G_RE = NDIM0G(IM)+(JN-IM)*2
       INDSP2G_IM = NDIM0G(IM)+(JN-IM)*2+1

       SPSTREAM(ILEV,IJSE)  = (1._JPRB-ALPHA)*SPSTREAM(ILEV,IJSE)  + &
         &                    SPG_AMP(JN)*alpha*(ZRAND_NOS(INDSP2G_RE)-0.5)
       SPSTREAM(ILEV,IJSE+1)= (1._JPRB-ALPHA)*SPSTREAM(ILEV,IJSE+1) + &
         &                   SPG_AMP(JN)*alpha*(ZRAND_NOS(INDSP2G_IM)-0.5)
     ELSE
       SPSTREAM(ILEV,IJSE)=0.0
       SPSTREAM(ILEV,IJSE+1)=0.0
     ENDIF
     IF (IM==0) THEN 
       SPSTREAM(ILEV,IJSE+1)=0 ! set imginary part of M=0 to zero
     ENDIF
   ENDDO   


ENDDO
ENDDO

ENDIF 
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURAND2',1,ZHOOK_HANDLE)
END SUBROUTINE SURAND2
