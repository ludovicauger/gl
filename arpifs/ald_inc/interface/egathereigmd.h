SUBROUTINE EGATHEREIGMD(PFGEGVNS,PFGEDVNS,PFGEGVND,PFGEDVND,&
                       &PFGEGVNQ,PFGEDVNQ,PFGEGVNU,PFGEDVNU)


!**** *EGATHEREIGMD*  - Gather partitioned eigenvectors to global form

!     Purpose.
!     --------
!           Gather global versions of FGExxxx on each PE. Global
!           versions are required to perform Jb calculations.

!**   Interface.
!     ----------
!        *CALL* *EGATHEREIGMD(...)

!        Explicit arguments :
!        --------------------
!        PFGExxxx        : Local Eigenvector arrays  (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Claude Fischer *Meteo-France*

!     Modifications.
!     --------------
!        Original  : 99-06-10
!        C. Fischer: 00-04-11 Removal of mysenda etc...
!        C. Fischer: 01-03-16 new mpl message passing
!     ------------------------------------------------------------------



USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDIM   , ONLY : NSMAX
USE YOMCT0   , ONLY : NPRTRW
USE YOMMP    , ONLY : NPRCIDS  ,&
            &NCOMBFLEN,MYSETV  ,MYSETW
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGEIGMD
USE YOMJG    , ONLY : FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,&
            &FGEDVND  ,FGEGVND  ,FGEDVNQ  ,FGEGVNQ
USE YEMMP    , ONLY : NUEMP    ,MYENS    ,NUEMPP   ,NEALLNS  ,&
            &NEPTRNS
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN)    :: PFGEGVNS (:,:), PFGEDVNS (:,:,:),&
                      &PFGEGVND (:,:), PFGEDVND (:,:,:),&
                      &PFGEGVNQ (:,:), PFGEDVNQ (:,:,:),&
                      &PFGEGVNU (:,:), PFGEDVNU (:,:,:)

END SUBROUTINE EGATHEREIGMD
