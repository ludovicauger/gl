      SUBROUTINE HRATOVOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &                     KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                     KDIM1,KDIM2,KVLENO,
     &                     PCMAREP,KCMAREP                         )

!**** SUBROUTINE HRATOVOUT - PROCESS OUTPUT HIGH RESOLUTION ATOVS REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT HIGH RESOLUTION ATOVS REPORT

!**   INTERFACE
!     ---------

!        CALL HRATOVOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
!                       KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
!                       KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                       KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                       PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
!                       KDIM1,KDIM2,KVLENO,
!                       PCMAREP,KCMAREP                         )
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

!        HRATOVOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK HIGH RES.
!     ATOVS RECORD IS BUILT UP FROM THE CMA REPORT.

!     EXTERNALS
!     ---------

!        REPEVST  - REPORT EVENTS/STATUS
!        ATOVPRESA - "PRESAT" FEEDBACK
!        ATOVSTHPW - THICKNESS/PWC FEEDBACK
!        THICKOUT - THICKNESS FEEDBACK
!        PWCOUT   - PWC FEEDBACK
!        RADIAOUT - RADIANCE FEEDBACK

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPDREP
      USE YOMCMA   , ONLY : NMXCRL   ,NMXATOCH
      USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE YOMCMHDR , ONLY : NCMLAT   ,NCMLON
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMFDBAC , ONLY : LFBREVST ,LFBREVE1 ,LFBREVE2 ,LFBRSTAT ,
     &            LFEEDTP  ,LTHPWTOG ,LFEEDRA  ,LPREASFB

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES(NPELEM)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM)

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


!*          1.2.1       ORIGINATING CENTRE AND APPLICATION

      ZCENTRE= 98.
      IF(L3DVAR)       THEN
        ZAPLIC = 61.
      ELSE
        ZAPLIC = 65.
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             SAVE VALUES FROM ORIGINAL BUFR REPORT
!                       -------------------------------------

!*
!-----------------------------------------------------------------------

!        3.             3D/4D VARIATIONAL ANALYSIS BUFR FEEDBACK 
!                       ----------------------------------------
!                       REPORT CREATION
!                       ---------------


!*          3.1         "PRESAT" FEEDBACK

      IF(LPREASFB)          THEN
        CALL ATOVPRESA(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &   KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &   KDIM1,KDIM2,KVLENO,
     &   PCMAREP,KCMAREP                         )
      ENDIF

!*          3.2         ANALYSIS REPORT FLAGS, EVENTS AND STATUS

      IF(LFBREVST.AND.
     &   (LFBREVE1.OR.
     &    LFBREVE2.OR.
     &    LFBRSTAT    ))    THEN

!*          3.2.1       APPLICATION CODE

        IF(L3DVAR)       THEN
          ZAPLEVST = 60.
        ELSE
          ZAPLEVST = 64.
        ENDIF

!*          3.2.2       FEEDBACK

        CALL REPEVST(ZCENTRE,ZAPLIC,ZAPLEVST,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO)
        LDTAKEN = .TRUE.
      ENDIF

!*          3.3         THICKNESS/PWC FEEDBACK

      IF(LFEEDTP)       THEN

!*          3.3.1       DO THEM TOGETHER

        IF(LTHPWTOG)      THEN
          CALL ATOVSTHPW(LDTAKEN,
     &     KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &     KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &     KDIM1,KDIM2,KVLENO,
     &     PCMAREP,KCMAREP                        )

!*          3.3.2       DO THICKNESSES/PWC ONE BY ONE

        ELSE

!*          3.3.2.1     THICKNESSES ONLY

          ITHLAY = 14
          CALL THICKOUT(LDTAKEN,ITHLAY,
     &     KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &     KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &     KDIM1,KDIM2,KVLENO,
     &     PCMAREP,KCMAREP                        )

!*          3.3.2.2     PWC ONLY

          IPWCLAY = 3
          CALL PWCOUT  (LDTAKEN,IPWCLAY,
     &     KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &     KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &     KDIM1,KDIM2,KVLENO,
     &     PCMAREP,KCMAREP                        )
        ENDIF
      ENDIF

!*          3.4         RADIANCE FEEDBACK

      IF(LFEEDRA)       THEN
        IMXATOCH = NMXATOCH
        CALL RADIAOUT(LDTAKEN,
     &   KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &   KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &   KDIM1,KDIM2,KVLENO,
     &   PCMAREP,KCMAREP,IMXATOCH               )
      ENDIF
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

      RETURN
      END SUBROUTINE HRATOVOUT
