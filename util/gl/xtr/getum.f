c Library:ver $RCSfile: getgrb.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: getgrb.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:03  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE GETUM(nx,ny,key,
     x                 pmsl,fis,ps,t2m,r2m,u10m,v10m,accprl,accprc,
     x                 ntotal,lunarc,um_fclen)
C

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE GRIBLIST

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER(KIND=jpim) ntyp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NX,NY,um_fclen
      REAL(KIND=jprb) ps(NX*NY),        pmsl(nx*ny),
     x     t2m(nx*ny),        r2m(nx*ny),
     x    u10m(nx*ny),       v10m(nx*ny),
     x  accprl(nx*ny),     accprc(nx*ny),
     x  ntotal(nx*ny),        fis(nx*ny)

      INTEGER(KIND=jpim) LUNARC

      TYPE(gribkey)  :: key

C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER(KIND=jpim) IERR
C
C-----------------------------------------------------------------------
C
C*    4.0   OPEN THE FIELD DATA BASE FILE
C

C
C-----------------------------------------------------------------------
C
C*     5.0   READ SURFACE DATA
C
C
C*             5.2  READ PS
C
      key%TTT = 103
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PMSL)

C
C*             5.2  READ PS
C
      key%TTT = 105
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
C
C
C
C*             5.4  2 metre temperature
C
      key%TTT = 105
      key%ppp = 011
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
C
C
C*             5.5  2 metre relative humidity
C
      key%TTT = 105
      key%ppp = 052
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,R2M)

C
C*             5.6  10 metre u wind component
C
      key%TTT = 105
      key%ppp = 033
      key%lll = 010
      CALL GREAD(LUNARC,NX,NY,KEY,U10M)
C
C
C*             5.7  10 metre v wind component
C
      key%TTT = 105
      key%ppp = 034
      key%lll = 010
      CALL GREAD(LUNARC,NX,NY,KEY,V10M)
C
C
C*             5.8  Total precipitation
C
      key%TTT = 105
      key%ppp = 061
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
      ACCPRC = 0._jprb
C
C
C     Total cloud cover

      key%TTT = 105
      key%ppp = 071
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

C
C     Orography
C 
      key%ttt = 105
      key%ppp = 006
      key%lll = 000
      key%ff  = 0
      CALL GREAD(LUNARC,NX,NY,KEY,FIS)
      key%ff = um_fclen

C
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
      CALL PBCLOSE(LUNARC,IERR)
C
C-----------------------------------------------------------------------
C
C

      RETURN
      END
