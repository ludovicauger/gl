      SUBROUTINE TRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,PPVOR,PPDIV,
     &                  PPT,PPQ,PPSP,KBUFLEN,KTYPE,LDFULLM,LDNEEDPS)

!**** *trstom * - transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.


!**   Interface.
!     ----------
!        *call* *trstom

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPQG   - humidity columns
!                             PSPSPG  - surface pressure
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPSP    - distributed surface pressure
!                             KBUFLEN - size of communication buffer
!                             KTYPE   - 1=transpose all fields
!                                       2=transpose T and Ps
!                                       3=do NOT transpose Ps
!                             LDFULLM -  .T. if full m-columns are used
!                             LDNEEDPS-  .T. if all PE's recv Ps

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original   : 95-10-01 
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block, change data structure
!        L. Isaksen : 96-12-12 New KTYPE added
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ
      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NLAGB    ,NPTRSV   ,
     &            NPTRSVF  ,NUMLL    ,NPTRLL   ,MYSENDB  ,MYRECVB  ,
     &            MYSENDSETB,MYRECVSETB,NPSURF   ,NPSP     ,NSPEC2V  ,
     &            NSPEC2VF
      USE YOMTAG   , ONLY : MTAGSM
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN) :: PSPVORG(:,:), PSPDIVG(:,:)
      REAL,INTENT(IN) :: PSPTG  (:,:), PSPQG  (:,:)
      REAL,INTENT(IN) :: PSPSPG (:)

      REAL,INTENT(OUT) :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(OUT) :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(OUT) :: PPSP (:)
      END SUBROUTINE TRSTOM
