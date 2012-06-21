      SUBROUTINE PRESCAFB(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE PRESCAFB - "PRESCAT" FEEDBACK

!        D. VASILJEVIC     ECMWF     18/4/95

!     PURPOSE
!     -------

!        PRESCAT FEEDBACK TO PRODUCE BUFR FEEDBACK RECORD

!**   INTERFACE
!     ---------

!        CALL PRESCAFB(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
!                      KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                      KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
!                      KDIM1,KDIM2,KVLENO,
!                      PCMAREP,KCMAREP                         )
!     WHERE:
!            LDTAKEN = REPORT TAKEN SWITCH
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB TYPE
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KEY     = BUFR KEY
!            KTDLSTI = INPUT NON EXPANDED BUFR DESCRIPTORS
!            KTDLENI = LEN. OF KTDLSTI
!            KTDEXPI = INPUT EXPANDED BUFR DESCRIPTORS
!            KTDEXLI = LEN. OF KTDEXPI
!            KTDLSTO = OUTPUT NON EXPANDED BUFR DESCRIPTORS
!            KTDLENO = LEN. OF KTDLSTO
!            KTDEXPO = OUTPUT EXPANDED BUFR DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXPO
!            PVALUES = EXPANDED BUFR VALUES
!            CDNAMES = EXPANDED BUFR NAMES
!            CDUNITS = EXPANDED BUFR UNITS
!            CDVALS  = EXPANDED BUFR CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KVLENO  = VALUES ARRAY LEN.
!            PCMAREP = CMA REPORT
!            KCMAREP = CMA REPORT

!        PRESCAFB IS CALLED BY SUBROUTINE SCATSOUT

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR "PRESCAT" FEEDBACK
!     RECORD IS BUILT UP FROM THE CMA REPORT.
!        IN ORDER TO PACK MANY REPORTS INTO A SINGLE BUFR RECORD, THEY
!     MUST ALL BE THE SAME LENGTH. ACCORDINGLY, WHENEVER THERE IS A DATA
!     PRESENT INDICATOR ARRAY, ALL VALUES ARE DEFINED TO BE PRESENT,
!     AND THE MISSING DATA INDICATOR IS SUPPLIED WHERE NECESSARY.


!     EXTERNALS
!     ---------

!        BUOCTMAP- MAP BUFR OBS./CODE TYPES
!        ENDRUN  - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBUFRLN  ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPDREP   ,NBTORASP
      USE YOMCMA   , ONLY : NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDI     ,EPSMAC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMHLN   ,NCMBLN   ,
     &            NCMLAT   ,NCMLON   ,NCMSCPFL
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMRBLN  ,NCMSCIRF ,
     &            NCMSCIRS ,NCMSCDIS
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

      REAL
     & PVALUES(NPVALS     )

     & ,PCMAREP(NMXCRL     )

!-----------------------------------------------------------------------

      INTEGER
     & KSUP    (NPSUP        ) , KSEC0  (NPSEC0       ) , KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2       ) , KSEC3  (NPSEC3       ) , 
     &  KSEC4 (NPSEC4)
     & ,KEY     (NPKEY        )

     & ,KTDLSTI (NPELEM       ) , KTDEXPI(NPELEM       )
     & ,KTDLSTO (NPELEM       ) , KTDEXPO(NPELEM       )

     & ,KDATA   (NPDREP       )

     & ,KCMAREP (NMXCRL       )

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!        1.             PRESET
!                       ------


!*          1.1         PRESET LOCAL VARIABLES

      ZLAT     = PCMAREP(NCMLAT)*RDEGREE
      ZLON     = PCMAREP(NCMLON)*RDEGREE

!*          1.2         VARIOUS PRESETS


!*          1.2.1       BUFR TYPE/SUB-TYPE MAPPING

      IBOTSQN = NMDI
      IBSTSQN = NMDI
      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',KBOBTYP ,KBCDTYP ,IBOTSQN,IBSTSQN)

!*          1.2.2       SOME BUFR REPORT POINTERS/LIMITS

      ILIM = NBUFRLN (IBSTSQN,IBOTSQN)
      IRSP = NBTORASP(IBSTSQN        )

!*          1.2.3        ORIGINATING CENTRE AND APPLICATIONS

      ZCENTRE= 98.

!*          1.2.3.1      GENERAL APPLICATIONS

      IF(L3DVAR)       THEN
        ZAPLIC = 61.
      ELSE
        ZAPLIC = 65.
      ENDIF

!*          1.2.3.2      "PRESCAT" APPLICATION

      ZPRESCAA  =100.
!*
!-----------------------------------------------------------------------

!        2.             "PRESCAT" FEEDBACK
!                       ------------------


!*          2.0         PRESET

      IOFF =  NCMFHL

!*          2.1         DESCRIPTORS
!                       1. ORIGINATING CENTRE
!                       2. APPLICATION
!                       3. RESIDUAL DISTANCE OF FIRST SOLUTION
!                       4. RESIDUAL DISTANCE OF SECOND SOLUTION
!                       5. PRESCAT PRODUCT FLAG
!                       6. SKILL

      KTDLSTO (KTDLENO+ 1) = 001031
      KTDLSTO (KTDLENO+ 2) = 001032

      KTDLSTO (KTDLENO+ 3) = 021226
      KTDLSTO (KTDLENO+ 4) = 021226
      KTDLSTO (KTDLENO+ 5) = 021225
!     DIDIER SAID TO USE NEW DESCRIPTOR (33215)
!     KTDLSTO (KTDLENO+ 6) = 033213
      KTDLSTO (KTDLENO+ 6) = 033215

      KTDLENO = KTDLENO + 6

!*          2.2         FIND OUT VALUES


!*          2.2.1       PRESCAT PRODUCT FLAG

      IPROFL  = KCMAREP(IOFF+NCMSCPFL)

!*          2.2.2       RESIDUAL DISTANCE OF FIRST AND SECOND SOLUTION,
!                       SKILL

      ZRESFS = RMDI
      ZRESSS = RMDI
      ZDIRSK = RMDI

      ISTART = KCMAREP(NCMHLN)
      IEND   = KCMAREP(NCMRLN) - 1
      ISKIP  = MAX(1,KCMAREP(NCMBLN))
      ICMAPO = KCMAREP(NCMHLN)
      DO JB = ISTART,IEND,ISKIP
        ICMATPO = ICMAPO + NCMFBL + NCMRBLN
        IF(KCMAREP(ICMAPO+NCMVNM).EQ.NVNUMB( 61).OR.
     &   KCMAREP(ICMAPO+NCMVNM).EQ.NVNUMB( 62)    )    THEN
          ZRESFS  = PCMAREP(ICMATPO+NCMSCIRF)
          ZRESSS  = PCMAREP(ICMATPO+NCMSCIRS)
          ZDIRSK  = PCMAREP(ICMATPO+NCMSCDIS)
          GO TO 230
        ENDIF
        ICMAPO = ICMAPO + KCMAREP(NCMBLN)
      ENDDO

!*          2.3         STORE VALUES

 230  CONTINUE
      PVALUES(KVLENO+ 1) = ZCENTRE
      PVALUES(KVLENO+ 2) = ZPRESCAA

      PVALUES(KVLENO+ 3) = ZRESFS
      PVALUES(KVLENO+ 4) = ZRESSS
      PVALUES(KVLENO+ 5) = IPROFL
      PVALUES(KVLENO+ 6) = ZDIRSK

      KVLENO = KVLENO + 6
!*
!-----------------------------------------------------------------------

!         3.            RETURN
!                       ------

      RETURN
      END SUBROUTINE PRESCAFB
