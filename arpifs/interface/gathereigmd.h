SUBROUTINE GATHEREIGMD(PFGEGVNS,PFGEDVNS,PFGEGVND,PFGEDVND,&
                       &PFGEGVNQ,PFGEDVNQ,PFGEGVNU,PFGEDVNU,&
                       &PFGEGVNO3,PFGEDVNO3)


!**** *GATHEREIGMD*  - Gather partitioned eigenvectors to global form

!     Purpose.
!     --------
!           Gather global versions of FGExxxx on each PE. Global
!           versions are required to perform Jb calculations.

!**   Interface.
!     ----------
!        *CALL* *GATHEREIGMD(...)

!        Explicit arguments :
!        --------------------
!        PFGExxxx        : Local Eigenvector arrays  (input)
!        LPBAL96TOT      : Jb correlation configuration control (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original  : 98-01-01
!        E. Holm   : 98-03-15 Ozone included (in call only).
!        E. Holm   : 98-03-25 Ozone included in program.
!        M.Hamrud   : 00-02-02  Removal of MYSENDV etc.
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NUMP     ,LSPO3
USE YOMCT0   , ONLY : NPRTRW
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : NPRCIDS  ,NUMPP    ,NPTRMS   ,NALLMS   ,&
            &NCOMBFLEN,MYSETV,MYSETW
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGEIGMD
USE YOMJG    , ONLY : FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,&
            &FGEDVND  ,FGEGVND  ,FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 , &
            &FGEGVNO3
USE MPL_MODULE


IMPLICIT NONE

REAL_B,INTENT(IN)    :: PFGEGVNS (:,:), PFGEDVNS (:,:,:),&
                      &PFGEGVND (:,:), PFGEDVND (:,:,:),&
                      &PFGEGVNQ (:,:), PFGEDVNQ (:,:,:),&
                      &PFGEGVNU (:,:), PFGEDVNU (:,:,:),&
                      &PFGEGVNO3(:,:), PFGEDVNO3(:,:,:)

END SUBROUTINE GATHEREIGMD
