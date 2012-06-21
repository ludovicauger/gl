      SUBROUTINE SPCMAD(CDCONF)


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,
     &            NSPEC2   ,NUMP
      USE YOMCT0   , ONLY : NMESSP   ,NPRTRV   ,LSIDG    ,LMESSP
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPSV     ,SPSP
      USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NPSP     ,
     &            NSPEC2V  ,NSPEC2VF
      USE YOMDYN   , ONLY : LIMPF

#ifdef DOC

!**** *SPCMAD* - Multi tasking interface to SPCAD

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPCAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPCMAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPCAD - Spectral space computations
!     ----------   INCINT - increment integer under lock
!                  Called by SPCHAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (MAR 1994): multitasking on zonal wave number.
!        L. Isaksen 96-02-20 Adapted for Message Passing
!        L. Isaksen 96-12-12 Merge Message Passing and SH-memory
!        E. Holm    : 97-08-20 Call to trmtos/trstom includes ozone
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      CHARACTER*1 CDCONF

      INTERFACE
#include "trmtos.h"
#include "trstom.h"
#include "spcsiad.h"
#include "spchorad.h"
#include "brptob.h"
      END INTERFACE

      REAL  ZSPVORG(NFLEVG*NMESSP,MAX(NSPEC2V,NSPEC2VF))
      REAL  ZSPDIVG(NFLEVG*NMESSP,MAX(NSPEC2V,NSPEC2VF))
      REAL  ZSPTG  (NFLEVG*NMESSP,MAX(NSPEC2V,NSPEC2VF))
      REAL  ZSPSPG (NMESSP*MAX(NSPEC2V,NSPEC2VF))
      REAL  ZDUM(NFLEVL*NMESSP,NSPEC2)
      REAL  ZDUMG(NFLEVG*NMESSP,MAX(NSPEC2V,NSPEC2VF))
      REAL  ZSPSV (1,1,1), ZSPAUX(1,1,1)
      REAL  ZSPTALLG(NFLEVG*NMESSP,NSPEC2)

!     ------------------------------------------------------------------


      IF(CDCONF.EQ.'A'.OR.CDCONF.EQ.'I'.OR.CDCONF.EQ.'P') THEN
        IF (.NOT.LMESSP.OR.
     &    (LMESSP.AND.(LSIDG.OR.LIMPF.OR.CDCONF.EQ.'P'))) THEN
          LLONEM=.TRUE.
          ISPEC2V=NSPEC2VF
        ELSE
          LLONEM=.FALSE.
          ISPEC2V=NSPEC2V
        ENDIF    

        IF (LMESSP) THEN
          
          CALL GSTATS(36,0)

!         Transpose spectral data to vertical columns
!         Vorticity is only required if LIMPF=.T.

          IF (NSPEC2.GT.0) THEN

!           Copies of surface pressure and temperature are required 
!           on all PE's

            IF(NPRTRV.GT.1) CALL BRPTOB(SPSP,SPT,ZSPTALLG)
            IM=-999
            CALL SPCHORAD(CDCONF,IM,1,NSPEC2,SPVOR,SPDIV,SPT,SPQ,SPSV,
     &                    SPSP,SPAUX,ZSPTALLG)
          ENDIF

!         Transpose spectral data to vertical columns
!         Vorticity is only required if LIMPF=.T.

          IF (LIMPF) THEN
            ITYPE=1
            I3DF=3+1
          ELSE
            ITYPE=4
            I3DF=1+1
          ENDIF

          IBUFLEN=MAX((I3DF*NFLSUR+NPSP)*NSPEC2,(I3DF*NFLEVG+1)*
     &      ISPEC2V)

          CALL GSTATS(36,2)
          CALL GSTATS(86,0)
          CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,
     &                ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &                IBUFLEN,ITYPE,LLONEM)

          CALL GSTATS(86,2)
          CALL GSTATS(36,3)
          IF (LLONEM) THEN

!           Each zonal wave number has to be treated separately

            DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
              IM=MYMS(JMLOCF)
              ISTA=NSPSTAF(IM)
              IEND=ISTA+2*(NSMAX+1-IM)-1
              IF (CDCONF.NE.'P') THEN
                CALL SPCSIAD(CDCONF,IM,ISTA,IEND,LLONEM,ISPEC2V,
     &                       ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)
              ELSE
!C            ""CALL SPOSAD(IM)""
                CALL ABOR1('SPCMAD: CALL TO SPOSAD NOT IMPLEMENTED')
              ENDIF
            ENDDO
          ELSE

!           All spectral colunms can be done in one go

            IF (NSPEC2V.GT.0) THEN
              IM=-999
              CALL SPCSIAD(CDCONF,IM,1,NSPEC2V,LLONEM,ISPEC2V,ZSPVORG,
     &                     ZSPDIVG,ZSPTG,ZSPSPG)
            ENDIF
          ENDIF

!         Transpose spectral data back to level structure

          CALL GSTATS(36,1)
          CALL GSTATS(86,3)
          CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &                SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,IBUFLEN,ITYPE,
     &                LLONEM,.FALSE.)
          CALL GSTATS(86,1)
         ELSE
          DO
            ICOUNT=INCINT(M,1)
            IF(ICOUNT.GT.NUMP) EXIT
            IM=MYMS(ICOUNT)
            ISTA=NSPSTAF(IM)
            IEND=ISTA+2*(NSMAX+1-IM)-1
            IF (CDCONF.NE.'P') THEN
!cli          CALL SPCHORAD(CDCONF,IM,ISTA,IEND,SPVOR,SPDIV,SPT,SPQ,
!cli &                      SPSV,SPSP,SPAUX,ZSPTALLG)
              CALL SPCHORAD(CDCONF,IM,ISTA,IEND,SPVOR,SPDIV,SPT,SPQ,
     &                      ZSPSV,SPSP,ZSPAUX,ZSPTALLG)
              CALL SPCSIAD(CDCONF,IM,ISTA,IEND,LLONEM,NSPEC2,
     &                     SPVOR,SPDIV,SPT,SPSP)
            ELSE
!C            ""CALL SPOSAD(IM)""
              CALL ABOR1('SPCMAD: CALL TO SPOSAD NOT IMPLEMENTED')
            ENDIF
          ENDDO
        ENDIF
      ENDIF
      RETURN
      END SUBROUTINE SPCMAD
