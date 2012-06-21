      SUBROUTINE SURAND1

#ifdef DOC

!**** *SURAND1*  - Initialize stochastic physics parameters - part 1

!     Purpose.
!     --------
!           Initialize stochastic physics

!**   Interface.
!     ----------
!        *CALL* *SURAND1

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
!        Original : 98-01-01

!     ------------------------------------------------------------------
#endif
      USE YOMCT0   , ONLY : LALLOPR, NPRINTLEV
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMGRB   , ONLY : NENSFNB
      USE YOMRIP   , ONLY : NINDAT, NSSSSS
      USE YOMLUN   , ONLY : NULOUT, NULNAM
      USE YOMCST   , ONLY : RDAY
      USE YOMSTOPH , ONLY : LSTOPH, NSTOCPHY, NFRSTOPH, AMAGSTOPH,
     &          ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV, RSTOPHT,
     &          RSTOPHQ

      IMPLICIT LOGICAL (L)

#include "namstoph.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

      INTEGER, DIMENSION(:), ALLOCATABLE :: ISEED

      IRADIX  = RADIX(ZTIM)
      IDIGITS = DIGITS(ZTIM)
      ZIRR1 = .5*(SQRT(5.)-1.)
      ZIRR2 = 1./(8.*ATAN(1.))

!*    1. Set default values.
!     ----------------------

!     1.1 Set implicit default values

!     LSTOPH     : logical, if .T. physical tendencies are perturbed
!     NSTOCPHY   : =1 if LSTOPH, otherwise =0
!     NFRSTOPH   : frequency (number of time steps) between two random 
!                  number generation calls
!     AMAGSTOPH  : magnitute of stochastic perturbation: denoting by
!                  p the tendency and by dp the tendency perturbation, then
!                  (1-AMAGSTOPH)<dp/p<(1+AMAGSTOPH)
!     ADLATSTOPH : latitudinal size of the box of grid points with the
!                  same random number (in degrees)
!     ADLONSTOPH : longitudinal size of the box of grid points with the
!                  same random number (in degrees)

      LSTOPH=.FALSE.
      NSTOCPHY=0
      NFRSTOPH=6
      AMAGSTOPH=0.5
      ADLATSTOPH=10.
      ADLONSTOPH=10.

!     -----------------------------------------------------------------

!*    2. Read Namelist
!     ----------------

      CALL POSNAM(NULNAM,'NAMSTOPH')
      READ(NULNAM,NAMSTOPH)

      WRITE(NULOUT,'('' >> Sub SURAND1 ,,'')')
      WRITE(NULOUT,'(
     & '' Logical to control stochastic physics, LSTOPH='',L1)') LSTOPH

!     Check that ADLONSTOPH>0 and ADLATSTOPH>0

      IF((ADLONSTOPH.LE.0.0).OR.(ADLATSTOPH.LE.0.0)) THEN
        CALL ABOR1('SURAND1: ADLONSTOPH or ADLATSTOPH le 0')
      ENDIF

!     2.1  If LSTOPH=.T. then allocate and seed

      IF (LSTOPH) THEN

        NSTOCPHY=1

        WRITE(NULOUT,'('' >> Setup for stochastic physics '')')
        WRITE(NULOUT,'('' Variables in common YOMSTOPH'')')
        WRITE(NULOUT,'('' Frequency of random generation NFRSTOPH ='',
     &   I10)')  NFRSTOPH
        WRITE(NULOUT,'(
     &   '' Magnitude of stochastic pertubation AMAGSTOPH ='',E12.5)')
     &   AMAGSTOPH
        WRITE(NULOUT,'('' Box size in lat (deg) ADLATSTOPH ='',E12.5)') 
     &   ADLATSTOPH
        WRITE(NULOUT,'('' Box size in long (deg) ADLONSTOPH='',E12.5)') 
     &   ADLONSTOPH

!*    2.1.1  Allocate 
!     ---------------

        LLP = NPRINTLEV.GE.1 .OR. LALLOPR
        IU = NULOUT

        ALLOCATE(RSTOPHU(NBDYSZ))
        IF(LLP)
     &    WRITE(IU,9) 'RSTOPHU  ',SIZE(RSTOPHU  ),SHAPE(RSTOPHU  )
        ALLOCATE(RSTOPHV(NBDYSZ))
        IF(LLP)
     &    WRITE(IU,9) 'RSTOPHV  ',SIZE(RSTOPHV  ),SHAPE(RSTOPHV  )
        ALLOCATE(RSTOPHT(NBDYSZ))
        IF(LLP)
     &    WRITE(IU,9) 'RSTOPHT  ',SIZE(RSTOPHT  ),SHAPE(RSTOPHT  )
        ALLOCATE(RSTOPHQ(NBDYSZ))
        IF(LLP)
     &    WRITE(IU,9) 'RSTOPHQ  ',SIZE(RSTOPHQ  ),SHAPE(RSTOPHQ  )

!*    2.1.2  Seed for random number generation
!     ----------------------------------------

        CALL RANDOM_SEED (SIZE=ISIZE)
        ALLOCATE (ISEED(ISIZE))

!       Generate a unique number from the date and the ensemble member
!       number (NENSFNB from yomgrb.h), as done in ../var/setran.F

        ZTIM = RJUDAT(NCCAA(NINDAT),NMM(NINDAT),NDD(NINDAT))
     &   -1720994.5 + REAL(NSSSSS,KIND(ZTIM))/86400.+1234567.*NENSFNB

!       Multiply by an irrational number to randmoise the bits and scale
!       to between 0 and 1.

        ZTIM = FRACTION(ZIRR1*ZTIM)

!       Loop over the number of seeds

        DO J=1,ISIZE

!     Reverse the bits and scale to between 0 and HUGE

          ZS = 0.
          ZT = ZTIM
          DO JDIGIT=1,IDIGITS
            ZT = ZT*IRADIX
            IS = INT(ZT)
            ZT = ZT-IS
            ZS = (ZS+IS)/IRADIX
          ENDDO

          ISEED(J) = 1 + 2*INT( (HUGE(ISEED(1))/2)*ZS )

!       Multiply by a different irrational number to avoid simply rotating
!       the seeds

          ZTIM = FRACTION (ZIRR2*ZTIM)
        ENDDO

!       Set the seeds

        CALL RANDOM_SEED (PUT = ISEED)
        WRITE (NULOUT,'('' Random seeding '')')
        WRITE (NULOUT,'('' Ensemble number NENSFNB='',I5)') NENSFNB
        WRITE (NULOUT,*) ' Random number seed(s) set to ',ISEED

        DEALLOCATE (ISEED)

!       Generate first set of random numbers

        CALL SURAND2
      ENDIF

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

!     ------------------------------------------------------------------

      RETURN
      END
