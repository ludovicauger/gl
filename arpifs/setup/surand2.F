      SUBROUTINE SURAND2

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
!     ------------------------------------------------------------------
#endif

      USE YOMSTOPH , ONLY : ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV, 
     &      RSTOPHT, RSTOPHQ
      USE YOMGC    , ONLY : GELAM     , GELAT
      USE YOMGEM   , ONLY : NBDYSZ
!     ------------------------------------------------------------------

      IMPLICIT LOGICAL (L)

      REAL,ALLOCATABLE :: ZGLPTSU(:,:), ZGLPTSV(:,:), ZGLPTST(:,:),
     &                    ZGLPTSQ(:,:)

      ZCONV = 45./ATAN(1.)
      ZEPS  = 1000.*TINY(Z)

!*    1.  Generate random numbers for stochastic physics
!     --------------------------------------------------

!     A random number r, 0<r<1, is generated for each box with
!     dimension ADLONSTOPH,ADLATSTOPH, and then used for all the
!     grid points inside that box.

!     1.1 A random number is generated for each box

      ALLOCATE(ZGLPTSU(NINT(360./ADLONSTOPH),NINT(180./ADLATSTOPH)))
      ALLOCATE(ZGLPTSV(NINT(360./ADLONSTOPH),NINT(180./ADLATSTOPH)))
      ALLOCATE(ZGLPTST(NINT(360./ADLONSTOPH),NINT(180./ADLATSTOPH)))
      ALLOCATE(ZGLPTSQ(NINT(360./ADLONSTOPH),NINT(180./ADLATSTOPH)))

      CALL RANDOM_NUMBER(ZGLPTSU(:,:))
      CALL RANDOM_NUMBER(ZGLPTSV(:,:))
      CALL RANDOM_NUMBER(ZGLPTST(:,:))
      CALL RANDOM_NUMBER(ZGLPTSQ(:,:))

!     1.2 A random number is defined for each grid point, so that
!         grid points inside the same box have the same random number

      DO JROF=1,NBDYSZ
        ZLON=GELAM(JROF)*ZCONV
        ZLAT=GELAT(JROF)*ZCONV

        ILATBOX=INT((90.-ZLAT)/(ADLATSTOPH+ZEPS))+1
        ILONBOX=INT(ZLON/(ADLONSTOPH+ZEPS))+1

        RSTOPHU(JROF)=ZGLPTSU(ILONBOX,ILATBOX)
        RSTOPHV(JROF)=ZGLPTSV(ILONBOX,ILATBOX)
        RSTOPHT(JROF)=ZGLPTST(ILONBOX,ILATBOX)
        RSTOPHQ(JROF)=ZGLPTSQ(ILONBOX,ILATBOX)
      ENDDO

      DEALLOCATE(ZGLPTSU, ZGLPTSV, ZGLPTST, ZGLPTSQ)

!     ------------------------------------------------------------------

      RETURN
      END
