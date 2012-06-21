      SUBROUTINE FGPHD(KFIELD,KFLD2,KM,PFBUF)


      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NFLEVL   ,
     &            NFTHER   ,NFPASS   ,LVOR     ,LGPQ
      USE YOMDYN   , ONLY : RCORDIT  ,HDFRVOR  ,HDFRT    ,HDFRQ    ,
     &            HDFRSV
      USE YOMGEM   , ONLY : NDGLU
      USE YOMLEG   , ONLY : RACTHE
      USE YOMMP    , ONLY : MYSETB   ,NPTRLL
      USE YOMFHD   , ONLY : RKDMN    ,RKVMN    ,RKTMN    ,RKQMN    ,
     &            RKSMN    ,RPWEN1   ,RPWEN2   ,RPWES1   ,
     &            RPWES2   ,RFHDVR   ,RFHDDV   ,RFHDT    ,RFHDQ    ,
     &            RFHDSV   ,RSCR     ,RSCRV    ,RSCRT    ,RSCRQ    ,
     &            RSCRS    ,RFDAL    ,RFVAL    ,RFTAL    ,
     &            RFQAL    ,RFSAL

#ifdef DOC

!**** *FGPHD* - Fourier space horizontal diffusion

!     Purpose.
!     --------
!            Fourier space horizontal diffusion

!**   Interface.
!     ----------
!       *CALL* *FGPHD(...)

!        Explicit arguments :  KFIELD -number of fields
!        --------------------  KFLD2 - maximum number of fields
!                              KM - zonal wavenumber
!                              PFBUF - arrays to be processed

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!       See documentation

!     Externals.   DIFIMI, DIFIM0 - solution of the 2x2 block tridiagonal
!     ----------                    linear systems

!     Author.
!     -------
!        M. TOLSTYKH

!     Modifications.
!     --------------
!        Original  :  14/10/96
!        L.Isaksen  12/12/96 : RCORDIT global
!        M.Tolstykh 11/12/97 : Bug correction

! -----------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)


      INTEGER,INTENT(IN)    :: KFIELD, KFLD2, KM
      REAL,INTENT(INOUT)    :: PFBUF(0:NDGLG+1,2*KFLD2)
      END SUBROUTINE FGPHD
