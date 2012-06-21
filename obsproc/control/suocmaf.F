      SUBROUTINE SUOCMAF(CDRUN)

!**** SUBROUTINE SUOCMAF - OLD CENTRAL MEMORY ARRAY FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET OLD CMA FORMAT

!**   INTERFACE
!     ---------

!        CALL SUOCMAF(CDRUN)
!     WHERE:
!           CDRUN = RUN TYPE

!        SUOCMAF IS CALLED BY

!**   METHOD
!     ------

!        OLD CMA FORMAT IS SET.

!**   EXTERNALS
!     ---------

!-----------------------------------------------------------------------



#include "implic.h"
      CHARACTER*(*)
     & CDRUN
!*
!-----------------------------------------------------------------------

!        1.       OLD CMA DDR FORMAT
!                 ------------------

#ifdef CRAY

!*          1.1   FIRST DDR


!*          1.1.1 INTEGER SECTION

      NOCM1LN =    1
      NOCM1IL =    2
      NOCM1NL =    3
      NOCM1NI =    4
      NOCM1TY =    5
      NOCM1P1 =    6
      NOCM1CT =    7
      NOCM1CD =    8
      NOCM1OT =    9
      NOCM1OD =   10
      NOCM1NS =   11
      NOCM1OP =   12
      NOCM1FT =   13
      NOCM1FD =   14
      NOCM101 =   15
      NOCM1ND =   16
      NOCM1DR =   17
      NOCM1LD =   18
      NOCM1MR =   19
      NOCM1RM =   20
      NOCM1NR =   21
      NOCM1SL =   22
      NOCM1SQ =   23
      NOCM1NF =   24
      NOCM1TM =   25
      NOCM1TO =   26
      NOCM1NT =   27
      NOCM1AL =   28
      NOCM1NC =   29
      NOCM1SC =   30

!*          1.1.2 CHARACTER SECTION

      NOCM1PV =    1
      NOCM1EN1=    2
      NOCM1EN2=    3
      NOCM1NUP=    4
      NOCM1CON=    5
      NOCM1NST=    6
      NOCM1VAT=    7

!*          1.2   SECOND DDR

      NOCM2LN =    1
      NOCM2IL =    2
      NOCM2NL =    3
      NOCM2NI =    4
      NOCM2T1 =    5
      NOCM2T2 =    6
      NOCM2P1 =    7
      NOCM2P2 =    8
      NOCM2TB =    9
      NOCM2TL =   10
      NOCM2TY =   11
      NOCM2TM =   12
      NOCM2NS =   13
      NOCM2SD =   14
      NOCM2FB =   15
      NOCM225 =   25  
      NOCM210 =   26
      NOCM211 =   27
      NOCM212 =   28
      NOCM2BL =   29
      NOCM2DT =   30
!*
!-----------------------------------------------------------------------

!        2.        CMA HEADER FORMAT
!                  -----------------

      NOHEACM =  17
      NOCMRLN =   1
      NOCMONM =   2
      NOCMBOX =   3
      NOCMOTP =   4
      NOCMITY =   5
      NOCMLAT =   6
      NOCMLON =   7
      NOCMDAT =   8
      NOCMETM =   9
      NOCMSID =  10
      NOCMALT =  11
      NOCMNLV =  12
      NOCMOEC =  13
      NOCMOFL =  14
      NOCMST1 =  15
      NOCMTLA =  16
      NOCMTLO =  17
!*
!-----------------------------------------------------------------------

!        3.        CMA BODY ENTRY FORMAT
!                  ---------------------

      NOCMBLN =   14
      NOCMVNM =    1
      NOCMPPP =    2
      NOCMPRL =    3
      NOCMPOB =    4
      NOCMVAR =    5
      NOCMOMF =    6
      NOCMOMA =    7
      NOCMOMI =    8
      NOCMOMN =    9
      NOCMOER =   10
      NOCMRER =   11
      NOCMFGE =   12
      NOCMPER =   13
      NOCMFLG =   14
      NOCMFC1 =   15
      NOCMFC2 =   16

      IF(CDRUN.EQ.'MAKE CMA')           THEN
        CALL INIIOCMF('DUMMY',1)
      ELSE
        NPREOBVN = 8HV.NO.003
        LOINCREM = LINCREM
        NORESUPD = NRESUPD
        NOUSDUPD = NUSDUPD
        NOODEPT  = NODEPT
      ENDIF

      IF(NPREOBVN.EQ.8HV.NO.003)        THEN
        IF(LOINCREM)        THEN
          DO JUADD =  1,NORESUPD
            NOCMIOM0(JUADD) = NOCMBLN + 1
            NOCMIFC1(JUADD) = NOCMBLN + 2
            NOCMIFC2(JUADD) = NOCMBLN + 3
            NOCMIOMN(JUADD) = NOCMBLN + 4
            NOCMBLN = NOCMBLN + 4

            DO JAD =  1,NOODEPT
              NOCMIOMI(JAD,JUADD) = NOCMBLN + JAD
            ENDDO
            NOCMBLN = NOCMBLN + NOODEPT
          ENDDO
        ELSE
          NOCMBLN = 16
          DO JAD =  1,NOODEPT
            NOCMOMIN(JAD      ) = NOCMBLN + JAD
          ENDDO
          NOCMBLN = NOCMBLN + NOODEPT
        ENDIF
      ELSE
        WRITE(NOUT,'('' PREOB VERSION: '',A,
     &   '' NOT ACCEPTABLE'')') NPREOBVN
        CALL ENDRUN
      ENDIF

      IF(CDRUN.EQ.'MAKE CMA')           THEN
        CALL FINIOCMF('DUMMY',1)
      ENDIF
#endif
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUOCMAF
