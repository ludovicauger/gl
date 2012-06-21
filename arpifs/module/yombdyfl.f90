      MODULE YOMBDYFL

      IMPLICIT NONE
      SAVE

!*     YOMBDYFL - COMPREHENSIVE OBSERVATION ARRAY BODY FORMAT
!*                      DEFINED IN SUBROUTINE SETCOF

!        D. VASILJEVIC     ECMWF   18/09/1984


!     FLAG BIT PATTERNS
!     WORD NO. / VARIABLE / TYPE /               MEANING               /
!     --------   --------   ----                 -------
!     NCFPOB      NPPOBP      I    BIT POSITIONS FOR RDB PRESS./GEOP.
!        "        NPPOOC      I    NO. OF BITS OCC. BY RDB PRESS./GEOP.
!        "        NPFOBP      I    BIT POSIT. FOR RDB PRESS./GEOP. FLAG
!        "        NPFOOC      I    NO. OF BITS OCC. BY RDB PRESS./GEOP.
!                                  FLAG
!     NCMFLG      NFDBBP      I    BIT POSITIONS FOR RDB FLAGS
!        "        NFDBOC      I    NO. OF BITS OCC. BY RDB FLAGS
!                                  RDB FLAGS ARE MADE OF:
!                                  -PRESSURE FLAGS
!                                  -VARIABLE FLAGS
!                                  -LEVEL ID/PRESSURE CODE
!        "        NPDBBP      I    BIT POS. FOR PRESSURE FLAG
!        "        NPDBOC      I    NO. OF BITS OCC. BY PRESS. FLAG
!        "        NVDBBP      I    BIT POS. FOR VARIABLE RDB FLAG
!        "        NVDBOC      I    NO. OF BITS OCC. BY VARIABLE FLAG
!        "        NCFBPS(7)   I    BIT PATTERN FOR PRESSURE/VARIABLE
!                                  FLAG:
!                                   HUMAN SUBSTITUTION
!                                   QUALITY CONTROL SUBSTITUTION
!                                   OVERIDE
!                                   FLAG
!                                   FLAG RAISED BY QC/HUMAN MONITOR
!                                   CONFIDENCE
!                                   USED BY PREVIOUS ANALYSIS
!        "        NINLBP      I    BIT POS. FOR LEVEL ID
!        "        NINLOC      I    NO. OF BITS OCC. BY LEVEL ID
!        "        NLIDPT(9)   I    LEVEL ID BIT PATTERN
!        "        NLIDPO      I    NO. BITS OCC. BY EACH INDICATOR IN LE
!                                  ID BIT PATTERN
!        "        NCDPBP      I    BIT POS. FOR PRESS. CODE, IF SYNOP
!        "        NCDPOC      I    NO. OF BITS OCC. BY PRESS. CODE
!                                 -LEVEL ID (BIT PATTERN)/PRESSURE CODE
!                                              LEVEL ID
!                                   MAX. WIND LEVEL
!                                   TROPOPAUSE
!                                   D PART
!                                   C PART
!                                   B PART
!                                   A PART
!                                   SURFACE LEVEL
!                                   SIGNIFICANT WIND LEVEL
!                                   SIGNIFICANT TEMPERATURE LEVEL
!                                              PRESSURE CODE
!                                   0 - SEA LEVEL
!                                   1 - STATION LEVEL PRESSURE
!                                   2 - 850MB LEVEL GEOPOTENTIAL
!                                   3 - 700MB LEVEL GEOPOTENTIAL
!                                   4 - 500GPM LEVEL PRESSURE
!                                   5 - 1000GPM LEVEL PRESSURE
!                                   6 - 2000GPM LEVEL PRESSURE
!                                   7 - 3000GPM LEVEL PRESSURE
!                                   8 - 8000GPM LEVEL PRESSURE
!                                   9 - 900MB LEVEL GEOPOTENTIAL
!                                   10- 1000MB LEVEL GEOPOTENTIAL
!                                   11- 500MB LEVEL GEOPOTENTIAL
!        "        NDACBP      I    BIT POS. OF "DATUM ACTIVE" INDIC.
!        "        NDACOC      I    NO. OF BITS OCC. BY "DATUM ACTIVE"
!        "        NDPSBP      I    BIT POS. OF "DATUM PASSIVE" INDIC.
!        "        NDPSOC      I    NO. OF BITS OCC. BY "DATUM PASSIVE"
!        "        NDRJBP      I    BIT POS. OF "DATUM REJECTED" INDIC.
!        "        NDRJOC      I    NO. OF BITS OCC. BY "DATUM REJECT."
!        "        NCDPOC      I    NO. OF BITS OCC. BY PRESS. CODE
!        "        NFGFBP      I    BIT POS. FOR "FIRST GUESS CHECK" FLAG
!        "        NFGFOC      I    NO.OF BITS OCC. BY" FIRST GUESS CHECK
!        "        NDPFBP      I    BIT POS. FOR BY "DEPATURE CHECK" FLAG
!        "        NDPFOC      I    NO. OF BITS OCC. BY "DEPARTURE CHECK"
!        "        NFNFBP      I    BIT POS. FOR "FINAL FLAG"
!        "        NFNFOC      I    NO. OF BITS OCC. BY "FINAL FLAG"
!        "        NCHKBP      I    BIT POS. FOR "CHECK DONE" INDIC.
!        "        NCHKOC      I    NO. OF BITS OCC. BY "CHECK DONE"
!        "        NSOBBP      I    BIT POS. FOR "SUP.OB" INDIC.
!        "        NSOBOC      I    NO. OF BITS OCC. BY "SUP.-OB"
!        "        NDEVBP      I    BIT POS. FOR DATUM EVENTS (25 OF THEM
!        "        NDEVOC      I    NO. OF BITS OCC. BY EACH DATUM EVENT

      INTEGER NFDBBP 
      INTEGER NFDBOC 
      INTEGER NPDBBP 
      INTEGER NVDBBP 
      INTEGER NINLBP 
      INTEGER NCDPBP 
      INTEGER NLIDPT(9) 
      INTEGER NPDBOC 
      INTEGER NVDBOC 
      INTEGER NCFBPS(7) 
      INTEGER NCFBOC(7) 
      INTEGER NINLOC 
      INTEGER NCDPOC 
      INTEGER NLIDPO 
      INTEGER NDACBP 
      INTEGER NDACOC 
      INTEGER NDPSBP 
      INTEGER NDPSOC 
      INTEGER NDRJBP 
      INTEGER NDRJOC 
      INTEGER NFGFBP 
      INTEGER NFGFOC 
      INTEGER NDPFBP 
      INTEGER NDPFOC 
      INTEGER NFNFBP 
      INTEGER NFNFOC 
      INTEGER NCHKBP 
      INTEGER NCHKOC 
      INTEGER NSOBBP 
      INTEGER NSOBOC 
      INTEGER NDEVBP(25) 
      INTEGER NDEVOC 
      INTEGER NPPOBP 
      INTEGER NPPOOC 
      INTEGER NPFOBP 
      INTEGER NPFOOC 

!-----------------------------------------------------------------------

      END MODULE YOMBDYFL
