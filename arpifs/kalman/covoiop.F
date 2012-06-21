      SUBROUTINE COVOIOP(KLUN)

!**** *COVOIOP*  - write all obs operator in direct access file

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOIOP(KLUN)

!     Explicit arguments :
!     --------------------
!        input: KLUN logical unit on which to write

!     Implicit arguments :
!     --------------------
!        input : observation file
!        output : obs operators, obs stderr and innovations in a file

!     Method.
!     -------
!        1. Initializations
!        2. Scan the obs file for all parameters in sequence
!        3. Build the obs operator for each one
!        4. Write it on disk

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-21 Francois Bouttier
!        Modified : 95-09-20 Heikki Jarvinen (New CMA-file format)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULUSR1
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,VKAH     ,VKAR     ,VKAZ
      USE YOMKAL   , ONLY : LVERBAN
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMCOCTP , ONLY : NTEMP
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMVAR

      IMPLICIT LOGICAL(L)
#include "fcobs.h"

!*    1. Initializations : unmark all obs
!        --------------------------------

      LLBUG=.FALSE.
      ITOTAL=0
      ILAST=1
      IF(MNBOTP(NTEMP).GT.0)THEN
        DO JLOC=1,MNBOTP(NTEMP)
          IADLOC = MOBPNT(MPROTP(NTEMP)+JLOC)
          ICMHLN = INTREA(ROBSAR(IADLOC+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IADLOC+NCMBLN))
          DO JWAG=1,INTREA(ROBSAR(IADLOC+NCMNLV))
            IADWAG=IADLOC+ICMHLN+(JWAG-1)*ICMBLN
!         mark all obs as discarded (999) to prepare selection marking
            ROBSAR(IADWAG+NCMFLG)=REAINT(999)
!         count the obs
            ITOTAL=ITOTAL+1
          ENDDO
        ENDDO
      ENDIF
      IF(LVERBAN) WRITE(NULOUT,*) 'COVOIOP: total ',ITOTAL,' obs'

!*    2. Scan obs array for all obs and write them
!        -----------------------------------------

      ICOUNT=0
      IF(MNBOTP(NTEMP).GT.0)THEN
        DO JLOC=1,MNBOTP(NTEMP)
          IADLOC=MOBPNT(MPROTP(NTEMP)+JLOC)
          DO JWAG=1,INTREA(ROBSAR(IADLOC+NCMNLV))
            ICMHLN = INTREA(ROBSAR(IADLOC+NCMHLN))
            ICMBLN = INTREA(ROBSAR(IADLOC+NCMBLN))
            IADWAG=IADLOC+ICMHLN+(JWAG-1)*ICMBLN
!         Type selection must be same as loops 392 and 522 in COVOIOB !
            IVNM=INTREA(ROBSAR(IADWAG+NCMVNM))
            ZVAL=ROBSAR(IADWAG+NCMVAR)

            IF((IVNM.EQ.1).OR.(IVNM.EQ.3).OR.(IVNM.EQ.4)) THEN
!           mark one obs
              INOW=IADWAG+NCMFLG
              ROBSAR(INOW)=REAINT(0)
!           Unmark the former if any
              IF(ICOUNT.GT.0) THEN
                ROBSAR(ILAST)=REAINT(999)
              ENDIF
!           compute the obs operator
              ICOUNT=ICOUNT+1
              IF(.NOT.LLBUG) LLBUF=LVERBAN
              IF(.NOT.LLBUG) LVERBAN=.FALSE.
              CALL COVOPOB(ICOUNT,JLOC,JWAG,1)
              IF(.NOT.LLBUG) LVERBAN=LLBUF
!            write it : obs oper, variance, innovation
              DO JJ=1,NVADIM
                VBZX(JJ)=VKAH(1,JJ)
              ENDDO
              WRITE(NULUSR1,REC=ICOUNT) VBZX,VKAR(1,1),VKAZ(1)
!           Memorize address for next iteration
              ILAST=INOW
            ENDIF
          ENDDO
        ENDDO
      ENDIF

      IF(LVERBAN)WRITE(NULOUT,*) 'total:',ICOUNT,' obs written.'

      RETURN
      END SUBROUTINE COVOIOP
