      SUBROUTINE EPRFIB0AD(KFLEV,KM,PREEL,PFFT,KSTAGP)

!**** *EPRFIB0AD* - Interface between gridpoint array and the temporary
!                     working array of the meridional FFT - adjoint

!     Purpose.
!     --------
!        To do an interface between the temporary working arrays of the
!        meridional FFT and the grid point arrays (called from EREESPAD)

!**   Interface.
!     ----------
!     *CALL* *EPRFIB0AD(KFLEV,KGD,PREEL,PFFT)*

!        Explicit arguments :
!        -------------------
!                 KFLEV  : number of fields
!                 KGD    : third dimension of gridpoint field
!                 PREEL  : gridpoint array
!                 PFFT   : temporary working array for Fourier transform

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-12 A. Horanyi rewrite transforms 
!                            according to ARPEGE (based on EPRFIB0) 
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
      USE YOMGEM   , ONLY : NBDYSZG
      USE YEMDIM   , ONLY : NDGLSUR

      INTEGER KFLEV
      REAL PREEL(NBDYSZG,KFLEV)
      REAL PFFT(NDGLSUR,2*KFLEV)
      INTEGER KM, KSTAGP(NDGSAG:NDGENG)

!     ------------------------------------------------------------------
!*       1.    INTERFACE BETWEEN GRIDPOINT AND WORKING ARRAYS
!              ------------------------------------------------


      DO JLEV=1,KFLEV
        JF=2*(JLEV-1)+1
        DO JGL   =1,NDGLG
          PFFT(JGL,JF  )  = PREEL(1+2*KM+KSTAGP(JGL),JLEV)
          PFFT(JGL,JF+1)  = PREEL(2+2*KM+KSTAGP(JGL),JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFIB0AD
