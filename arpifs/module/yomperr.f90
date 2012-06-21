      MODULE YOMPERR

      IMPLICIT NONE
      SAVE


!*     YOMPERR - PERSISTENCE ERROR

!        D. VASILJEVIC   ECMWF     15/9/94


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     UPM10070    R      MAX. PER. ERR. OVER 24HR (U) 1000-700hPa
!     UPM69925    R      MAX. PER. ERR. OVER 24HR (U)  699-250hPa
!     UPM24900    R      MAX. PER. ERR. OVER 24HR (U)  249-  0hPa
!     VPM10070    R      MAX. PER. ERR. OVER 24HR (V) 1000-700hPa
!     VPM69925    R      MAX. PER. ERR. OVER 24HR (V)  699-250hPa
!     VPM24900    R      MAX. PER. ERR. OVER 24HR (V)  249-  0hPa
!     GPM10070    R      MAX. PER. ERR. OVER 24HR (GEOP.) 1000-700hPa
!     GPM69925    R      MAX. PER. ERR. OVER 24HR (GEOP.)  699-250hPa
!     GPM24900    R      MAX. PER. ERR. OVER 24HR (GEOP.)  249-  0hPa
!     TPM10070    R      MAX. PER. ERR. OVER 24HR (T) 1000-700hPa
!     TPM69925    R      MAX. PER. ERR. OVER 24HR (T)  699-250hPa
!     TPM24900    R      MAX. PER. ERR. OVER 24HR (T)  249-  0hPa

!     UP110070    R      MAX. PER. ERR. OVER 1HR (U) 1000-700hPa
!     UP169925    R      MAX. PER. ERR. OVER 1HR (U)  699-250hPa
!     UP124900    R      MAX. PER. ERR. OVER 1HR (U)  249-  0hPa
!     VP110070    R      MAX. PER. ERR. OVER 1HR (V) 1000-700hPa
!     VP169925    R      MAX. PER. ERR. OVER 1HR (V)  699-250hPa
!     VP124900    R      MAX. PER. ERR. OVER 1HR (V)  249-  0hPa
!     GP110070    R      MAX. PER. ERR. OVER 1HR (GEOP.) 1000-700hPa
!     GP169925    R      MAX. PER. ERR. OVER 1HR (GEOP.)  699-250hPa
!     GP124900    R      MAX. PER. ERR. OVER 1HR (GEOP.)  249-  0hPa
!     TP110070    R      MAX. PER. ERR. OVER 1HR (T) 1000-700hPa
!     TP169925    R      MAX. PER. ERR. OVER 1HR (T)  699-250hPa
!     TP124900    R      MAX. PER. ERR. OVER 1HR (T)  249-  0hPa

      REAL UPM10070 
      REAL UPM69925 
      REAL UPM24900 
      REAL VPM10070 
      REAL VPM69925 
      REAL VPM24900 
      REAL GPM10070 
      REAL GPM69925 
      REAL GPM24900 
      REAL TPM10070 
      REAL TPM69925 
      REAL TPM24900 
      REAL UP110070 
      REAL UP169925 
      REAL UP124900 
      REAL VP110070 
      REAL VP169925 
      REAL VP124900 
      REAL GP110070 
      REAL GP169925 
      REAL GP124900 
      REAL TP110070 
      REAL TP169925 
      REAL TP124900 
      REAL RPERER1 



!-----------------------------------------------------------------------

      END MODULE YOMPERR
