      SUBROUTINE FITSPEC(PSPEC,KSTRUNK,PBETA0,PBETA1)

      USE YOMDIM   , ONLY : NSMAX    ,NSPEC2G
      USE YOMLAP   , ONLY : NASM0G

#ifdef DOC

!**** *FITSPEC*  - linear fit of spectrum to (n*(n+1))**P

!     Purpose.  GRIB allows for "complex packing" of spectral
!     --------  coeficients. This means that a sub-spectrum
!               is not packed and for the rest a multiplying
!               factor of (n*(n+1))**p, where n is the total
!               wave-number, is applied before packing. This routine
!               produces an optimal P (-PBETA1) based on the field
!               itself.


!**   Interface.
!     ----------
!        *CALL* *FITSPEC(...)

!        Explicit arguments :   PSPEC   - spectral field
!        --------------------   KSTRUNK - truncation of "non-packed" 
!                                         part of spectrum
!                               PBETA0  - linear fit par.  (output)
!                               PBETA1  - linear fit par.  (output)


!        Implicit arguments :  
!        --------------------

!     Method.
!     -------
!        If F(n,m) = (n*(n+1))**(-P) * G(n,m) where F(n,m) is the
!     original spectral field and n the total wavenumber the aim
!     is to minimize G in a 1 norm with respect to P.This can only
!     partially be achieved. What we do is to to compute H(n) where
!     H(n)=max(F(n,m)) with respect to m. We then perform a least 
!     square fit for the equation log(H(n))=beta0+beta1*log(n*(n+1)).
!     To ensure a better fit for the lower end of the spectrum we
!     apply an (arbitrary) weighting funtion W(n)=1./(n-kstrunk+1)
!     before fitting.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Seber, G.A.F. (1979). Linear Regression Analyses.
!        John Wiley and Sons

!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 94-05-05
!       Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PSPEC(NSPEC2G)
      REAL ZW(0:NSMAX),ZNORM(0:NSMAX)

!     ------------------------------------------------------------------

!*       1.    BEST FIT.
!              ---------


!*       1.1   INITIAL COMPUTATIONS


      ISMIN = KSTRUNK+1
      ISMAX = NSMAX
      ZEPS  = EPSILON(Z)

!*       1.2   SET UP WEIGHTS

      ZZ=REAL(ISMAX-ISMIN+1)
      DO JN=ISMIN,ISMAX      
        ZW(JN) = ZZ/REAL(JN-ISMIN+1)
      ENDDO

!*       1.3   COMPUTE NORMS

      DO JN=ISMIN,ISMAX
        ZNORM(JN) = 0.0
      ENDDO
      DO JM=0,NSMAX
        DO JIR=0,MIN(1,JM)
          DO JN=MAX(ISMIN,JM),ISMAX
            INM=NASM0G(JM)+(JN-JM)*2+JIR
            ZNORM(JN) = MAX(ZNORM(JN),ABS(PSPEC(INM)))
          ENDDO  
        ENDDO
      ENDDO
      DO JN=ISMIN,ISMAX
        ZNORM(JN)=MAX(ZNORM(JN),ZEPS)
        IF(ZNORM(JN).EQ.ZEPS) THEN
          ZW(JN) = 100.*ZEPS
        ENDIF   
      ENDDO

!*       1.4   LINEAR FIT

      ZXMW  = 0.0
      ZYMW  = 0.0
      ZWSUM = 0.0
      DO JN=ISMIN,ISMAX
        ZX    = LOG(REAL(JN*(JN+1)))
        ZY    = LOG(ZNORM(JN))
        ZXMW  = ZXMW+ZX*ZW(JN)
        ZYMW  = ZYMW+ZY*ZW(JN)
        ZWSUM = ZWSUM+ZW(JN)
      ENDDO
      ZXMW  = ZXMW/ZWSUM
      ZYMW  = ZYMW/ZWSUM
      ZSUM1 = 0.0
      ZSUM2 = 0.0
      DO JN=ISMIN,ISMAX
        ZX    = LOG(REAL(JN*(JN+1)))
        ZY    = LOG(ZNORM(JN))
        ZSUM1 = ZSUM1+ZW(JN)*(ZY-ZYMW)*(ZX-ZXMW)
        ZSUM2 = ZSUM2+ZW(JN)*(ZX-ZXMW)**2
      ENDDO

      PBETA1 = ZSUM1/ZSUM2     
      PBETA0 = ZYMW-PBETA1*ZXMW

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FITSPEC
