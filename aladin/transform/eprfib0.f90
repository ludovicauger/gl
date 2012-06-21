      SUBROUTINE EPRFIB0(KFLEV,KM,PREEL,PFFT,KSTAGP)

!**** *EPRFIB0* - Interface between gridpoint array and the temporary
!                     working array of the meridional FFT

!     Purpose.
!     --------
!        To do an interface between the temporary working arrays of the
!        meridional FFT and the grid point arrays (called from EREESPESM)

!**   Interface.
!     ----------
!     *CALL* *EPRFIB0(KFLEV,KGD,PREEL,PFFT,KFTM)*

!        Explicit arguments :
!        -------------------
!                 KFLEV  : number of fields
!                 KGD    : third dimension of gridpoint field
!                 PREEL  : gridpoint array
!                 PFFT   : temporary working array for Fourier transform
!                 KFTM   : 2*(KM2-KM1+1)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-06
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
      USE YOMGEM   , ONLY : NBDYSZG
      USE YEMDIM   , ONLY : NDGLSUR

      REAL PREEL(NBDYSZG,KFLEV)
      REAL PFFT(NDGLSUR,2*KFLEV)
      INTEGER KM, KSTAGP(NDGSAG:NDGENG)

!     ------------------------------------------------------------------

!*       1.    INTERFACE BETWEEN GRIDPOINT AND WORKING ARRAYS
!              ------------------------------------------------


      DO JLEV  =1,KFLEV
        JF=2*(JLEV-1)+1
        DO JGL   =1,NDGLG
          PFFT(JGL,JF)=PREEL(1+2*KM+KSTAGP(JGL),JLEV)
          PFFT(JGL,JF+1)=PREEL(2+2*KM+KSTAGP(JGL),JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFIB0
