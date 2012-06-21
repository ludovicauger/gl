      SUBROUTINE SUCMABRD(LDINCREM,LDCANARI)

!**** SUBROUTINE SUCMABRD - CMA RUN DEPENDENT BODY ENTRY FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET CMA RUN DEPENDENT BODY ENTRY FORMAT

!**   INTERFACE
!     ---------

!        CALL SUCMABRD(LDINCREM,LDCANARI)
!     WHERE:
!           LDINCREM = INCREMENTAL SWITCH 
!           LDCANARI = CANARI SWITCH (FRENCH OI)

!        SUCMABRD IS CALLED BY SUCMAF

!**   METHOD
!     ------

!        CMA RUN DEPENDENT BODY ENTRY FORMAT IS SET.

!**   EXTERNALS
!     ---------

!        GETADDEP - GET ADDITIONAL DEP. POINTERS

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXUP   ,JPMXAD
      USE YOMCMA   , ONLY : NODEPT   ,NRESUPD
      USE YOMCMBDY , ONLY : NCMRBLN  ,NCMRBIN  ,NCMRBRN  ,NCMIOM0  ,
     &            NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,NCMIOMSN ,NCMRBVC  ,
     &            NCMRBPIO ,NCMRBOE

#include "implic.h"
!*

!        1.       BODY ENTRY, RUN DEPENDENT PART FORMAT
!                 -------------------------------------


!*          1.0   PRESET RUN DEPENDENT PART BODY ENTRY LENGTH

      NCMRBLN = 0
      NCMRBIN = 0
      NCMRBRN = 0

      IDIM1   = JPMXAD
      IDIM2   = JPMXUP
      INODEP  = NODEPT

!          1.0.1 CANARI RUN (french O.I.)

      NCMRBVC = 0
      NCMRBPIO= 0
      NCMRBOE = 0
!*
!-----------------------------------------------------------------------

!        2.       INCREMENTAL RUN
!                 ---------------

      IF(LDINCREM)        THEN  

!*          2.1   UPDATE INFO.

        DO JUADD =  1,NRESUPD
          NCMIOM0 (JUADD) =  NCMRBLN + 1
          NCMIFC1 (JUADD) =  NCMRBLN + 2
          NCMIFC2 (JUADD) =  NCMRBLN + 3
          NCMIOMN (JUADD) =  NCMRBLN + 4
          NCMRBLN = NCMRBLN + 4

!*          2.2   ADDITIONAL DEPARTURES (CALL A ROUTINE TO FUDGE
!                 COMPILER BUG)

!        DO 2202  JAD =  1,NODEPT
!        NCMIOMSN(JAD,JUADD) = NCMRBLN + JAD
!2202    CONTINUE
          IUPDNO  = JUADD
          IOFFSET = NCMRBLN
          CALL GETADDEP(NCMIOMSN,IDIM1,IDIM2,INODEP,IUPDNO,IOFFSET)

          NCMRBLN = NCMRBLN + NODEPT
          NCMRBRN = NCMRBLN
        ENDDO

!          2.3   CANARI RUN (french O.I.)

        IF(LDCANARI)                  THEN
          NCMRBIN  = NCMRBIN + 1
          NCMRBRN  = NCMRBRN + 2
          NCMRBLN  = NCMRBLN + 3

          NCMRBVC  = 1
          NCMRBPIO = NRESUPD*(4+NODEPT) + 1
          NCMRBOE  = NRESUPD*(4+NODEPT) + 2
        ENDIF
!*
!-----------------------------------------------------------------------

!        3.       NON-INCREMENTAL RUN
!                 -------------------

      ELSE

!*          3.1   ADDITIONAL DEPARTURES

!        DO 3101  JAD =  1,NODEPT
!        NCMIOMSN(JAD,    1) = NCMRBLN + JAD
!3101    CONTINUE
        IUPDNO  = 1
        IOFFSET = NCMRBLN
        CALL GETADDEP(NCMIOMSN,IDIM1,IDIM2,INODEP,IUPDNO,IOFFSET)
        NCMRBLN = NCMRBLN + NODEPT
        NCMRBRN = NCMRBRN + NODEPT

!          3.2   CANARI RUN (french O.I.)

        IF(LDCANARI)                  THEN
          NCMRBIN  = NCMRBIN + 1
          NCMRBRN  = NCMRBRN + 2
          NCMRBLN  = NCMRBLN + 3

          NCMRBVC  = 1
          NCMRBPIO = NODEPT + 1
          NCMRBOE  = NODEPT + 2
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.       PACKED INFO. (THERE ARE NONE)
!                 -----------------------------

!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUCMABRD
