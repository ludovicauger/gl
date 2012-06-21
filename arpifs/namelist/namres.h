C     ------------------------------------------------------------------
C*    NAMELIST NAMRES
C
C
#ifdef DOC
C
C
C NFRRES = RESTART FILE INTERVAL
C NUMRFS = NUMBER OF CONCURRENT RESTART FILES BEFORE DELETION
C NRESTS = LIST OF RESTART TIMES
C       (1) = NR (positive),
C          THEN NRESTS(2..)*NR  DEFINES time-steps for RESTART FILE CREATION
C       (1) = NR (negative),
C          THEN NRESTS(2..)*NR  DEFINES hours      for RESTART FILE CREATION
C LSDHM = .TRUE. if time stamp is written as 'ddddhhmm' ; else time stamp
C         is controlled by LINC
C
#endif
C
C     ------------------------------------------------------------------
      NAMELIST/NAMRES/NFRRES,NUMRFS,NRESTS,LSDHM
C
C     ------------------------------------------------------------------

