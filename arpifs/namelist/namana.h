C
C        D. VASILJEVIC   ECMWF     01/03/1990
C
#ifdef DOC
C
C     NAME                 MEANING                         DEFAULT
C     ----                 -------                         -------
C
C     ALATNB  NORTHERN BOUNDARY OF ANALYSIS AREA             90.
C     ALATSB  SOUTHERN BOUNDARY OF ANALYSIS AREA            -90.
C     ALONWB  WESTERN BOUNDARY OF ANALYSIS AREA            -180.
C     ALONEB  EASTERN BOUNDARY OF ANALYSIS AREA             180.
C     ALEVINF INFERIOR PRESSURE LEVEL OF ANALYSIS AREA   120000.
C     ALEVSUP SUPERIOR PRESSURE LEVEL OF ANALYSIS AREA        1.
#endif
      NAMELIST/NAMANA/
     1 ALATNB  ,ALATSB  ,ALONWB  ,ALONEB  ,ALEVINF ,ALEVSUP
C
C     ------------------------------------------------------------------
C
