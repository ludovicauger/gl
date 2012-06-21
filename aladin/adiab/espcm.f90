      SUBROUTINE ESPCM(CDCONF)


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,
     &            NSPEC2   ,NUMP     ,NFPASS
      USE YOMCT0   , ONLY : NMESSP   ,LSIDG    ,LMESSP   ,
     &            LNHDYN
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPSPD    ,SPSVD     ,SPSP
      USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
      USE YOMDYN   , ONLY : LIMPF
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *ESPCM* - Multi tasking interface to SPC

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *ESPCM(CDCONF)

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
!             INCINT (increment integer under lock)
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
!        R. El Khatib : 98-01-13 (plug ESPOS if DM).
!        Phasing by M. Zitouni (98-12-10) : Remove MYSETB,NPTRMF,NSPSTAF and
!                   NPSP because they are not used
      ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     DUMMY:
      CHARACTER*1,INTENT(IN) :: CDCONF

      INTERFACE
#include "etrmtos.h"
#include "etrstom.h"
      END INTERFACE

!     LOCAL:
      REAL  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
      REAL  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
      REAL  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
      REAL  ZSPQG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
      REAL  ZSPSVG (NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP,NFPASS)
      REAL  ZSPSPG (MAX(NSPEC2V,NSPEC2VF)*NMESSP)

      REAL, ALLOCATABLE :: ZSPSPDG(:,:), ZSPSVDG(:,:)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

      IF (LNHDYN) THEN
        INH=1
      ELSE
        INH=0
      ENDIF
      ALLOCATE(ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP*INH))
      ALLOCATE(ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP*INH))


!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

      IF(CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'I'.OR.
     &  CDCONF.EQ.'P'.OR.CDCONF.EQ.'N'.OR.CDCONF.EQ.'Y') THEN

        IF (.NOT.LMESSP.OR.
     &    (LMESSP.AND.(LSIDG.OR.LIMPF))) THEN
          LLONEM=.TRUE.
          ISPEC2V=NSPEC2VF
        ELSE
          LLONEM=.FALSE.
          ISPEC2V=NSPEC2V
        ENDIF    

        IF (LMESSP) THEN

          IF (CDCONF.EQ.'P') THEN

!           * FILTERING OF FULL-POS SPECTRAL FIELDS.

            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              CALL ESPOS(IM)
            ENDDO

          ELSE

!           * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
!       Old way : 

            I3DF=4+(2*INH)
            IBUFLEN=MAX((I3DF*NFLSUR+1)*NSPEC2,(I3DF*NFLEVG+1)*
     &       NSPEC2V)

            CALL GSTATS(54,0)
            CALL ETRMTOS(SPVOR,SPDIV,SPT,SPQ,SPSP,SPSPD,SPSVD,
     &       ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSPG,ZSPSPDG,ZSPSVDG,IBUFLEN)
            CALL GSTATS(54,2)

            CALL GSTATS(9,0)
            IF (NSPEC2V.GT.0) THEN
              CALL ESPCDM(CDCONF,ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSPG,
     &         ZSPSVG,ZSPSPDG,ZSPSVDG,NSPEC2V)
            ENDIF
            CALL GSTATS(9,2)

            CALL GSTATS(54,3)
            CALL ETRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSPG,ZSPSPDG,
     &       ZSPSVDG,SPVOR,SPDIV,SPT,SPQ,SPSP,SPSPD,SPSVD,IBUFLEN) 
            CALL GSTATS(54,1)
            CALL GSTATS(9,3)

            CALL GSTATS(9,1)
          ENDIF

        ELSE

          DO
            ICOUNT=INCINT(M,1)
            IF(ICOUNT.GT.NUMP) EXIT
            IM=MYMS(ICOUNT)
            IF (CDCONF.EQ.'P') THEN
              CALL ESPOS(IM) 
            ELSE
              CALL ESPCSM(CDCONF,IM)
            ENDIF
          ENDDO

        ENDIF

      ELSE
        IF (CDCONF.NE.'0') THEN
          WRITE (NULOUT,*) 'CDCONF(9:9) = ', CDCONF
          CALL ABOR1('CONFIGURATION NOT ALLOWED: CHECK CDCONF')
        ENDIF
      ENDIF

      DEALLOCATE(ZSPSPDG)
      DEALLOCATE(ZSPSVDG)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPCM
