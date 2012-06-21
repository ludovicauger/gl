      SUBROUTINE COMPRES

!**** *COMPRES* - COMPRESS THE EXTENDED CMA FILE FOR ASSIMILATION

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995

!*    PURPOSE
!     -------

!           THE EXTENDED CMA (ECMA) FILE CONTAINS ALL THE OBSERVATIONS.
!     IN THE ASSIMILATION, HOWEVER, ONLY A SUBSET OF OBSERVATIONS IS
!     ACTUALLY USED.
!     THE OBSERVATIONS REJECTED/FLAGGED DUE TO FIRST GUESS CHECKING/BLACK-
!     LISTING/DATA SELECTION/THINNING WILL BE REMOVED AND THE RESULTING
!     COMPRESSED CMA (CCMA) FILE WILL THEN BE USED IN THE ASSIMILATION.
!     DDR/HEADER/BODIES ARE UPDATED ACCORDINGLY.

!*    INTERFACE
!     ---------

!*    *CALL* *COMPRES*

!*    METHOD
!     ------

!        LOOP OVER THE CMA AND CHECK THE REPORT/DATUM STATUS AND MAXIMUM
!     FLAG. REMOVE FROM CMA, IF NECESSARY, BY REPOSITIONING THE REPORT.

!     EXTERNALS
!     ---------

!        GERSTA   - GET REPORT STATUS
!        UPDDR    - UPDATE THE DDR
!        GEDSTA   - GET DATUM STATUS
!        WRITEOBA - WRITE OBSERVATION ARRAY (CMA)

!     MODIFICATIONS
!     -------------
!       97-02-14   Heikki Jarvinen : Make a local copy of the report
!*   ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBFNUM
      USE YOMCT0   , ONLY : LMESSP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBDD2
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOV  ,NTSLNTV  ,NTSLSCA
      USE YOMCMDDR , ONLY : NCD1MR   ,NCD1RM   ,NCD1TO   ,NCD1NSY  ,
     &            NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,NCD1NTE  ,NCD1NPI  ,
     &            NCD1NSM  ,NCD1NT   ,NCD1NPA  ,NCD1SC   ,NCD1AL   ,
     &            NCD2TL   ,NCD2TY   ,NCD2TM
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMIRLN  ,NCMHLN   ,NCMBLN   ,
     &            NCMBILN  ,NCMNLV
      USE YOMTVRAD , ONLY : JPSLAY

      IMPLICIT LOGICAL (L)


      INTEGER IRSTA(4), IDSTA(4)
      CHARACTER*6 CLCCMA
      REAL,POINTER :: ZREPORT(:)

#include "fcobs.h"
!*
!     ----------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

      WRITE(NULOUT,'('' *** COMPRESSING ECMA TO CCMA '')')
!*
!           1.1   OBSERVATION ARRAY POINTERS

      IALLN  = 0
      IMAXRL = 0
      ICURPO = 0
      INEWPO = ICURPO
!*
!           1.2   NUMBER OF OBSERVATION FILES

      IF(NOBFNUM.NE.1) THEN
        WRITE(NULOUT,'('' ERROR IN COMPRES '')')
        WRITE(NULOUT,'('' - NUMBER OF OBSERVATION FILES '',I4)') NOBFNUM
        CALL ABOR1('COMPRES: NO. OBSERVATION FILES .NE. 1')
      ENDIF
!*
!           1.3   UPDATE THE DDR2

      MOBDD2(NCD2TL,NOBFNUM) = JPSLAY
      MOBDD2(NCD2TY,NOBFNUM) = JPSLAY
      MOBDD2(NCD2TM,NOBFNUM) = JPSLAY

!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE OBSERVATION ARRAY (CMA)
!                 -------------------------------------
!*
!           2.0   START LOOP

      OBS_LOOP: DO JOBS = 1, NOBTOT
!*
!           2.1   COLLECT ALL RELEVANT HEADER INFORMATION BEFORE
!                 ANY RE-POSITIONING

        ICMRLN  = INTREA(ROBSAR(ICURPO+NCMRLN ))
        ICMIRLN = INTREA(ROBSAR(ICURPO+NCMIRLN))
        ICMHLN  = INTREA(ROBSAR(ICURPO+NCMHLN ))
        ICMBLN  = INTREA(ROBSAR(ICURPO+NCMBLN ))
        ICMBILN = INTREA(ROBSAR(ICURPO+NCMBILN))
        ICMNLV  = INTREA(ROBSAR(ICURPO+NCMNLV ))
        IOLDPO  = INEWPO
!*
!           2.1   (DE)ALLOCATE AND MAKE A COPY OF THE REPORT

        IF(ICMRLN.GT.IALLN) THEN
          IALLN = ICMRLN
          IF(ASSOCIATED(ZREPORT)) DEALLOCATE (ZREPORT)
          ALLOCATE(ZREPORT(ICMRLN))
        ENDIF
        DO J = 1, ICMRLN
          ZREPORT(J) = ROBSAR(ICURPO+J)
        ENDDO
!*
!           2.3   REMOVE REPORT IF STATUS IS REJ/BLA. UPDATE DDR

        CALL GERSTA(ZREPORT(1),ICMRLN,INSTA,IRSTA)
        IF(IRSTA(3).EQ.1 .OR. IRSTA(4).EQ.1) THEN
          CALL UPDDR(ICURPO,NOBFNUM)
!*
!           2.4   STUDY THE CONTENT OF AN ACTIVE REPORT

        ELSEIF(IRSTA(1).EQ.1) THEN
!*
!           2.5   RE-POSITION THE HEADER OF A NON-REMOVED REPORT

          DO JHPOS = 1, ICMHLN
            ROBSAR(INEWPO+JHPOS) = ROBSAR(ICURPO+JHPOS)
          ENDDO
          INEWPO = INEWPO + ICMHLN
!*
!           2.6   LOOP OVER THE BODY ENTRIES; INITIALIZE HEADER INFO

          INRJLV  = 0
          IREJRL  = ICMRLN
          IREJIRL = ICMIRLN
!*
!           2.7   REMOVE DATUM IF STATUS IS NOT ACTIVE

          DO JNLV = 1, ICMNLV
            ILEV = ICURPO+ICMHLN+(JNLV-1)*ICMBLN
            CALL GEDSTA(ZREPORT(1),ICMRLN,JNLV,INSTA,IDSTA)
            IF(IDSTA(1).NE.1) THEN
              INRJLV  = INRJLV  + 1
              IREJRL  = IREJRL  - ICMBLN
              IREJIRL = IREJIRL - ICMBILN
            ELSE
!*
!           2.8   RE-POSITION A NON-REMOVED DATUM

              DO JHPOS = 1, ICMBLN
                ROBSAR(INEWPO+JHPOS) = ROBSAR(ILEV+JHPOS)
              ENDDO
              INEWPO = INEWPO + ICMBLN               
            ENDIF
          ENDDO
!*
!           2.9   UPDATE REPORT HEADER AND TOTAL LENGTH OF CMA

          ROBSAR(IOLDPO+NCMRLN)  = IREJRL
          ROBSAR(IOLDPO+NCMIRLN) = IREJIRL
          ROBSAR(IOLDPO+NCMNLV)  = ICMNLV - INRJLV
          IF(IREJRL.GT.IMAXRL) IMAXRL = IREJRL
          IF(INRJLV.GT.0) THEN
            IDIFF = INRJLV*ICMBLN
            MOBDD1(NCD1AL,NOBFNUM) = MOBDD1(NCD1AL,NOBFNUM) - IDIFF
          ENDIF
!*
!           2.10  A PASSIVE REPORT

        ELSEIF(IRSTA(2).EQ.1) THEN
          CONTINUE
        ENDIF
!*
!           2.11  UPDATE THE POINTERS

        ICURPO = ICURPO + ICMRLN
!*
!     2.12  CLOSE THE LOOP

      ENDDO OBS_LOOP
!*
!     -----------------------------------------------------------------

!        3.       UPDATE DDR AND SOME PARAMETERS
!                 ------------------------------
!*
!           3.1   MAXIMUM LENGTH OF DATA RECORD (IN DDR)

      MOBDD1(NCD1MR,NOBFNUM) = IMAXRL
!*
!           3.2   MAXIMUM LENGTH OF CMA REPORT (IN DDR)

      MOBDD1(NCD1RM,NOBFNUM) = IMAXRL
!*
!           3.3   ACTUAL NUMBER OF OBSERVATIONS IN ROBSAR (IN YOMDIMO)

      NOBTOT = MOBDD1(NCD1TO,NOBFNUM)
!*
!           3.4   ADDRESSES FOR DIFFERENT TIME SLOTS (IN YOMECTAB)

      NTSLPT(NOBFNUM) = 0
!*
!           3.5   NO. OF TOVS FOR DIFFERENT TIME SLOTS

      NTSLTOV(NOBFNUM) = MOBDD1(NCD1NT, NOBFNUM)
     &                 + MOBDD1(NCD1NSM,NOBFNUM)
!*
!           3.6   NO. OF NON-TOVS FOR DIFFERENT TIME SLOTS

      NTSLNTV(NOBFNUM) = MOBDD1(NCD1NSY,NOBFNUM)
     &                 + MOBDD1(NCD1NAI,NOBFNUM)
     &                 + MOBDD1(NCD1NSA,NOBFNUM)
     &                 + MOBDD1(NCD1NDB,NOBFNUM)
     &                 + MOBDD1(NCD1NTE,NOBFNUM)
     &                 + MOBDD1(NCD1NPI,NOBFNUM)
     &                 + MOBDD1(NCD1NPA,NOBFNUM)
!*
!           3.7   NO. OF SCATT. FOR DIFFERENT TIME SLOTS

      NTSLSCA(NOBFNUM) = MOBDD1(NCD1SC,NOBFNUM)
!*
!     -----------------------------------------------------------------

!        4.       I/O OF COMPRESSED CMA AND PRINT STATISTICS
!                 ------------------------------------------
!*
!           4.1   CREATE FILE NIME FOR COMPRESSED CMA

      IF(.NOT.LMESSP) THEN
        WRITE(CLCCMA,'(A,I2.2)') 'ccma',NOBFNUM
        WRITE(NULOUT,'('' ** WRITE-OUT COMPRESSED CMA '')')
        WRITE(NULOUT,'(''    FILE NAME    : '',A)') CLCCMA
!*
!           4.2   WRITEOUT

        IADDRC=NTSLPT(NOBFNUM)+1
        CALL WRITEOBA(IUNIT,CLCCMA,NOBFNUM,IADDRC)
!*
!           4.3   RE-SHUFFLE COMPRESSED CMA FOR MINIMIZATION

      ELSEIF(LMESSP) THEN
        CALL RESCCMA
      ENDIF
!*
!           4.4   RELEASE THE SPACE

      IF(ASSOCIATED(ZREPORT)) DEALLOCATE (ZREPORT)
!*
!     -----------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE COMPRES
