!*    NAMELIST NAMSCC  - OBSERVATION SCREENING CONTROL PARAMETERS
!
!        HEIKKI JARVINEN     ECMWF     15/03/1996
!
#ifdef DOC
!
!     NAME                        MEANING
!     ----                        -------
!
!     LSCDPR    SCREENING DIAGNOSTIC PRINTOUT (DEFAULT = .FALSE.)
!               - CONTROLS THE AMOUNT OF PRINTOUT IN SCREENING RUN
!     LSCRE4D     L    OBSERVATION SCREENING IN 4D-MODE (DEFAULT .F. = 3D-MODE)
!     LSIGL       L    USE SIGNIFICANT LEVEL DATA (R/S+PILOT) - NOT Z! (T)
!     LSUMUPTOVS  L    SUM UP 211 AND 212 TOVS TO 7 LAYERS (F)

!     RMIND_TOV  - Minimum distance (degrees) between TOVS obs
!     RFIND_TOV  - Average distance (degrees) between TOVS obs
!     RMIND_SSMI - Minimum distance (degrees) between SSMI obs
!     RFIND_SSMI - Average distance (degrees) between SSMI obs
!     RMIND_SATOB - Minimum distance (degrees) between SATOB obs
!     RFIND_SATOB - Average distance (degrees) between SATOB obs
!
#endif
      NAMELIST/NAMSCC/
     & LSCDPR ,LSCRE4D, LSIGL, LSUMUPTOVS,
     & RMIND_TOV, RFIND_TOV, RMIND_SSMI, RFIND_SSMI,
     & RMIND_SATOB, RFIND_SATOB
!
!     ------------------------------------------------------------------
!
