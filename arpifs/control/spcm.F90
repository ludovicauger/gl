SUBROUTINE SPCM(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMCT0   , ONLY : LSIDG    ,LFULLIMP  ,NPRTRV
USE YOMCT3   , ONLY : NSTEP
USE YOMLAP   , ONLY : MYMS
USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,&
            &SPQ      ,SPO3    ,SPSV     ,SPSP
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NPSP     ,&
            &NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LIMPF    ,LVERFLT
USE YOMFIMP  , ONLY : SPVORX, SPTX, SPSPX, SPDIVX

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: I3DF, ICOUNT, IEND, IM, ISPEC2V, ISTA, ITYPE, JMLOCF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLONEM

!     LOCAL REAL SCALARS
REAL_B :: Z


#ifdef DOC

!**** *SPCM* - Multi tasking interface to SPC

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPCM(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!          See #include below.

!     Method.
!     -------

!     Externals.
!     ----------
!       Called by SPCH.
!       Calls SPOS,SPCSI,SPCHOR.
!             TRMTOS,TRSTOM (transposition routines)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (JAN 1994): multitasking on zonal wave number.
!        Modified by R. El Khatib (94-04-06) Full-POS implementation
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        L. Isaksen : 96-12-12 Merge Message Passing and SH-memory
!        K. YESSAD: 97-06-09 A-level parallelisation of FULL-POS spectral fit
!                            (plug SPOS if DM).
!        E. Holm    : 97-08-20 Call to trmtos/trstom includes ozone
!        M. Szczech: 00-04-18 Add horizontal diffusion for thermodynamic ozon
!        D.Salmond (15-10-01) FULLIMP mods
------------------------------------------------------------------
#endif




!     DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF

INTERFACE
#include "trmtos.h"
#include "trstom.h"
#include "spcsi.h"
#include "spcsix.h"
#include "spchor.h"
#include "brptob.h"
END INTERFACE

!     LOCAL:
REAL_B ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZDUM(NFLEVL,NSPEC2)
REAL_B ::  ZDUMG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPVORGX(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPDIVGX(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPTGX  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPSPGX (MAX(NSPEC2V,NSPEC2VF))
LOGICAL :: LTEMP

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

LTEMP=.FALSE.

IF (LSIDG.OR.LIMPF.OR.LFULLIMP) THEN
  LLONEM=.TRUE.
  ISPEC2V=NSPEC2VF
ELSE
  LLONEM=.FALSE.
  ISPEC2V=NSPEC2V
ENDIF

IF(.NOT.LFULLIMP)THEN

  IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'P') THEN


    IF (CDCONF == 'P') THEN

!           * FILTERING OF FULL-POS SPECTRAL FIELDS.

      CALL SPOS

    ELSE

!           * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.

      IF (CDCONF /= 'F') THEN

!             Transpose spectral data to vertical columns
!             Vorticity is only required if LIMPF=.T. OR LVERFLT=.T.

        IF (LIMPF.OR.LVERFLT) THEN
          ITYPE=1
          I3DF=3+1
        ELSE
          ITYPE=4
          I3DF=1+1
        ENDIF

        CALL GSTATS(54,0)
        CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,&
         &ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
         &ITYPE,LLONEM)
        CALL GSTATS(54,2)

        CALL GSTATS(9,0)
        IF (LLONEM) THEN

!               Each zonal wave number has to be treated separately

CALL GSTATS(1029,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1)&
!$OMP&PRIVATE(JMLOCF,IM,ISTA,IEND)
          DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
            IM=MYMS(JMLOCF)
            ISTA=NSPSTAF(IM)
            IEND=ISTA+2*(NSMAX+1-IM)-1
            CALL SPCSI(CDCONF,IM,ISTA,IEND,LLONEM,ISPEC2V,&
             &ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)
          ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1029,1)

        ELSE

!               All spectral colunms can be done in one go

          IF (NSPEC2V > 0) THEN
            IM=-999
            CALL SPCSI(CDCONF,IM,1,NSPEC2V,LLONEM,ISPEC2V,ZSPVORG,&
             &ZSPDIVG,ZSPTG,ZSPSPG)
          ENDIF

        ENDIF

!             Transpose spectral data back to level structure

        CALL GSTATS(9,2)
        CALL GSTATS(54,3)
        CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
         &SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,ITYPE,&
         &LLONEM,.TRUE.)
      
        CALL GSTATS(54,1)
        CALL GSTATS(9,3)
      ELSE
        CALL GSTATS(9,0)
      ENDIF

!           * HORIZONTAL DIFFUSION, FILTERING ECPOS FIELDS, NUDGING.

      IF (NSPEC2 > 0) THEN

! CALL TO BRPTOB NOT NEEDED AS TRMTOS FILLS SPSP FOR ALL BSET PROCESSORS

        CALL SPCHOR(CDCONF,1,NSPEC2,SPVOR,SPDIV,SPT,SPQ,SPO3,&
         &SPSV,SPSP,SPAUX)
      
!             To make sure SPSP(:) is not used inadvertently if NPSP.NE.1

        IF (NPSP /= 1) SPSP(:)=HUGE(Z)
      ENDIF
      CALL GSTATS(9,1)
      
    ENDIF

  ENDIF

ELSE

  IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'P' &
   & .OR.CDCONF == 'T') THEN


    IF (CDCONF == 'P') THEN

!           * FILTERING OF FULL-POS SPECTRAL FIELDS.

      CALL SPOS

    ELSE

!           * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.

      IF (CDCONF /= 'F') THEN

!           * HORIZONTAL DIFFUSION, FILTERING ECPOS FIELDS, NUDGING.

      IF (NSPEC2 > 0) THEN

! CALL TO BRPTOB TO FILL SPSP FOR ALL BSET PROCESSORS

        IF(NPRTRV > 1) CALL BRPTOB(SPSP,SPT,ZDUM,LTEMP)
        CALL SPCHOR(CDCONF,1,NSPEC2,SPVOR,SPDIV,SPT,SPQ,SPO3,&
         &SPSV,SPSP,SPAUX)

!             To make sure SPSP(:) is not used inadvertently if NPSP.NE.1

        IF (NPSP /= 1) SPSP(:)=HUGE(Z)
      ENDIF
!             Transpose spectral data to vertical columns
!             Vorticity is only required if LIMPF=.T.

        IF (LIMPF) THEN
          ITYPE=1
          I3DF=3+1
        ELSE
          ITYPE=4
          I3DF=1+1
        ENDIF

        CALL GSTATS(54,0)
        CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,&
         &ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
         &ITYPE,LLONEM)
        CALL TRMTOS(SPVORX,SPDIVX,SPTX,ZDUM,ZDUM,SPSPX,&
         &ZSPVORGX,ZSPDIVGX,ZSPTGX,ZDUMG,ZDUMG,ZSPSPGX,&
         &ITYPE,LLONEM)
        CALL GSTATS(54,2)

        CALL GSTATS(9,0)
        IF (LLONEM) THEN

!               Each zonal wave number has to be treated separately

CALL GSTATS(1030,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1)&
!$OMP&PRIVATE(JMLOCF,IM,ISTA,IEND)
          DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
            IM=MYMS(JMLOCF)
            ISTA=NSPSTAF(IM)
            IEND=ISTA+2*(NSMAX+1-IM)-1
            CALL SPCSIX(CDCONF,IM,ISTA,IEND,LLONEM,ISPEC2V,&
             &ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,&
             &ZSPVORGX,ZSPDIVGX,ZSPTGX,ZSPSPGX)
          ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1030,1)

        ELSE

!               All spectral colunms can be done in one go

          IF (NSPEC2V > 0) THEN
            IM=-999
            CALL SPCSIX(CDCONF,IM,1,NSPEC2V,LLONEM,ISPEC2V,&
             &ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,&
             &ZSPVORGX,ZSPDIVGX,ZSPTGX,ZSPSPGX)
          ENDIF

        ENDIF

!             Transpose spectral data back to level structure

        CALL GSTATS(9,2)
        CALL GSTATS(54,3)
        CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
         &SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,ITYPE,&
         &LLONEM,.TRUE.)
        CALL TRSTOM(ZSPVORGX,ZSPDIVGX,ZSPTGX,ZDUMG,ZDUMG,ZSPSPGX,&
         &SPVORX,SPDIVX,SPTX,ZDUM,ZDUM,SPSPX,ITYPE,&
         &LLONEM,.TRUE.)

        CALL GSTATS(54,1)
        CALL GSTATS(9,3)
      ELSE
        CALL GSTATS(9,0)
      ENDIF

      CALL GSTATS(9,1)

    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPCM
