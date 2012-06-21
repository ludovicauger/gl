      SUBROUTINE FTTCDIR(KGL1,KGL2,KNDGSA,KNDGEN,KPROMA,KFIELDS,KWORK
     &                  ,KDIMTRIGS,KNMEN
     &                  ,KNLOEN,KNSTABUF,KNCIST,KNFAX,PTRIGS,PGA,PWORK)

#ifdef DOC
!**** *FTTCDIR* - Direct Fourier transform
!                 Version of FTDIR without common blocks, can be used
!                 for a geometry different from the model geometry and
!                 for general applications.

!     Purpose.
!     --------
!        Tranform from grid point space to Fourier space.

!**   Interface.
!     ----------
!        *CALL* *FTTCDIR(...)*

!        Explicit arguments :
!        --------------------
!          INPUT:
!            KGL1         - first row of latitude.
!            KGL2         - last row of latitude.
!            KNDGSA       - lower bound for Gaussian/Lobatto latitudes,
!                           including extrapolar latitudes.
!            KNDGEN       - upper bound for Gaussian/Lobatto latitudes,
!                           including extrapolar latitudes.
!            KPROMA       - dimension for grid-point arrays.
!            KFIELDS      - number of fields in PGA.
!            KWORK        - dimension of PWORK.
!            KDIMTRIGS    - first dimension for array PTRIGS.
!            KNMEN        - for a latitude row JGL, KNMEN(JGL) is
!                           the zonal truncation.
!            KNLOEN       - for a latitude row JGL, KNLOEN(JGL) is
!                           the number of grid-points.
!            KNSTABUF     - start address for each row in grid-point buffers.
!            KNCIST       - start address for each row in grid-point field
!                           in buffer.
!            KNFAX        - first array necessary for Fourier transforms.
!            PTRIGS       - second array necessary for Fourier transforms.
!          INPUT/OUTPUT:
!            PGA          - grid point array.
!                           as input contains grid-point values.
!                           as output contains Fourier coefficients.
!            PWORK        - working array for the FFT.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------


!     Externals.
!     ----------
!         ZERO - set part of array to zero
!         FFT99 - from ECLIB (see ECLIB documentation)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-16
!        =91-08-02= Mats Hamrud and Philippe Courtier uv formulation
!                                                     Physic's data flow
!                                                     t-dt initialization
!                                                     grid extensions
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into FTTCDIR.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of obsolete comments about poles.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) :: KGL1
      INTEGER,INTENT(IN) :: KGL2
      INTEGER,INTENT(IN) :: KNDGSA
      INTEGER,INTENT(IN) :: KNDGEN
      INTEGER,INTENT(IN) :: KPROMA
      INTEGER,INTENT(IN) :: KFIELDS
      INTEGER,INTENT(IN) :: KWORK
      INTEGER,INTENT(IN) :: KNMEN(KNDGSA:KNDGEN)
      INTEGER,INTENT(IN) :: KNLOEN(KNDGSA:KNDGEN)
      INTEGER,INTENT(IN) :: KNSTABUF(KNDGSA:KNDGEN)
      INTEGER,INTENT(IN) :: KNCIST(KNDGSA:KNDGEN)
      INTEGER,INTENT(IN) :: KNFAX(19,KNDGSA:KNDGEN)
      REAL,INTENT(IN)    :: PTRIGS(KDIMTRIGS,KNDGSA:KNDGEN)
!     INPUT/OUTPUT:
      REAL,INTENT(INOUT) :: PGA(KPROMA,KFIELDS)
      REAL,INTENT(INOUT) :: PWORK(KWORK)
!     Interface not yet done.

!     ------------------------------------------------------------------

!*       1.    Reset to 0 outside truncation, Fourier transform.
!              -------------------------------------------------

      DO JGL=KGL1,KGL2
        IST=MIN(KNLOEN(JGL)+1,2*(KNMEN(JGL)+1)+1)
        ILEN=KNLOEN(JGL)+3-IST
        IJUMP=KPROMA

        CALL FFT99(PGA(KNCIST(JGL),1),PWORK,
     &             PTRIGS(1,JGL),KNFAX(1,JGL),1,KPROMA,
     &             KNLOEN(JGL),KFIELDS,-1)
        CALL ZERO(PGA(IST+KNSTABUF(JGL),1),ILEN,IJUMP,KFIELDS)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FTTCDIR


