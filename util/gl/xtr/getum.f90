! Library:ver $RCSfile: getgrb.F,v $, $Revision: 3.2 $
! checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $
! $State: Exp $, $Locker:  $
! $Log: getgrb.F,v $
! Revision 3.2  2000/02/24 09:46:42  ksm
! ""
!
! Revision 3.1  1999/09/21 12:38:03  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE GETUM(nx,ny,key,                                       &
     &                 pmsl,fis,ps,t2m,r2m,u10m,v10m,accprl,accprc,     &
     &                 ntotal,lunarc,um_fclen)
!

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE GRIBLIST

      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim) ntyp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NX,NY,um_fclen
      REAL(KIND=jprb) ps(NX*NY),        pmsl(nx*ny),                    &
     &     t2m(nx*ny),        r2m(nx*ny),                               &
     &    u10m(nx*ny),       v10m(nx*ny),                               &
     &  accprl(nx*ny),     accprc(nx*ny),                               &
     &  ntotal(nx*ny),        fis(nx*ny)

      INTEGER(KIND=jpim) LUNARC

      TYPE(gribkey)  :: key

!
!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) IERR
!
!-----------------------------------------------------------------------
!
!*    4.0   OPEN THE FIELD DATA BASE FILE
!

!
!-----------------------------------------------------------------------
!
!*     5.0   READ SURFACE DATA
!
!
!*             5.2  READ PS
!
      key%TTT = 103
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PMSL)

!
!*             5.2  READ PS
!
      key%TTT = 105
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
!
!
!
!*             5.4  2 metre temperature
!
      key%TTT = 105
      key%ppp = 011
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
!
!
!*             5.5  2 metre relative humidity
!
      key%TTT = 105
      key%ppp = 052
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,R2M)

!
!*             5.6  10 metre u wind component
!
      key%TTT = 105
      key%ppp = 033
      key%lll = 010
      CALL GREAD(LUNARC,NX,NY,KEY,U10M)
!
!
!*             5.7  10 metre v wind component
!
      key%TTT = 105
      key%ppp = 034
      key%lll = 010
      CALL GREAD(LUNARC,NX,NY,KEY,V10M)
!
!
!*             5.8  Total precipitation
!
      key%TTT = 105
      key%ppp = 061
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
      ACCPRC = 0._jprb
!
!
!     Total cloud cover

      key%TTT = 105
      key%ppp = 071
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

!
!     Orography
!
      key%ttt = 105
      key%ppp = 006
      key%lll = 000
      key%ff  = 0
      CALL GREAD(LUNARC,NX,NY,KEY,FIS)
      key%ff = um_fclen

!
!
!-----------------------------------------------------------------------
!
!*      6.0 CLOSE THE FIELD DATA BASE FILE
!
      CALL PBCLOSE(LUNARC,IERR)
!
!-----------------------------------------------------------------------
!
!

      RETURN
      END
