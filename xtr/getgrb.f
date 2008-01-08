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
      SUBROUTINE GETGRB(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,
     x                  t2m,q2m,u10m,v10m,accprl,accprc,
     x                  qs,sn,z0,ntotal,vis,mask,land_limit,
     X                  AFULL,BFULL,AHALF,BHALF,
     X                  LUNARC)
C

      USE TYPES
      USE GRIBLIST

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER ntyp,ityp
      PARAMETER(ntyp=5)
      INTEGER NLEV,NX,NY
      REAL FIS(NX*NY),         PS(NX*NY),
     X       T(NX*NY,NLEV),     Q(NX*NY,NLEV),
     X       u(NX*NY,NLEV),     v(NX*NY,NLEV),
     x      ts(nx*ny),
     x     t2m(nx*ny),        q2m(nx*ny),
     x    u10m(nx*ny),       v10m(nx*ny),
     x  accprl(nx*ny),     accprc(nx*ny),
     x      qs(nx*ny),         sn(nx*ny),vis(nx*ny),
     x      z0(nx*ny),     ntotal(nx*ny),fmask(nx*ny),
     x  twork(nx*ny,ntyp),fwork(nx*ny,ntyp),work(nx*ny)
      REAL    AFULL(NLEV),BFULL(NLEV),
     x        AHALF(nlev+1),BHALF(nlev+1),land_limit
      INTEGER LUNARC

      LOGICAL mask(nx*ny)

      TYPE(gribkey)  :: key
      TYPE(geometry) :: geo

C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER IERR,ILEV
C
C-----------------------------------------------------------------------
C
C*    4.0   OPEN THE FIELD DATA BASE FILE
C

!     LGRIBPRINT= .FALSE.
!     CALL GROPEN(LUNARC,'fort.10')
      !CALL print_allkeys(glist%key,glist%nkey)
      key = glist%key(2)
C
C-----------------------------------------------------------------------
C
C*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
C
C*             5.1  READ FIS
C
      key%TTT = 105
      key%ppp = 006
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,FIS)
C
C
C*             5.2  READ PS
C
      key%TTT = 105
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
C
C
C*              5.3  READ MODEL LEVEL FIELDS
C
      KEY%TTT = 109
      DO 500 ILEV=1,NLEV
         KEY%LLL = ILEV
C
C
C*                5.3.3  TEMPERATURE
C
      key%ppp = 011
      CALL GREAD(LUNARC,NX,NY,KEY,T(:,ILEV))
C
C
C*                5.3.4  HUMIDITY
C
      key%ppp = 051
      CALL GREAD(LUNARC,NX,NY,KEY,Q(:,ILEV))
C
C
C*                5.3.3  U COMPONENT
C
      key%ppp = 033
      CALL GREAD(LUNARC,NX,NY,KEY,U(:,ILEV))
C
C
C*                5.3.4  V COMPONENT
C
      key%ppp = 034
      CALL GREAD(LUNARC,NX,NY,KEY,V(:,ILEV))
C

  500 CONTINUE
C
C*             5.4  2 metre temperature
C
      key%TTT = 105
      key%ppp = 011
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
C
C
C*             5.5  2 metre specific humidity
C
      key%TTT = 105
      key%ppp = 051
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,Q2M)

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
C*             5.8  large scale precipitation
C
      key%TTT = 105
      key%ppp = 062
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
C
C*             5.9  convective precipitation
C
      key%TTT = 105
      key%ppp = 063
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRC)
C
C
C*             5.10  surface temperature
C
      key%TTT = 105
      key%ppp = 011
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,TS)

      IF (key%pos == -1 ) THEN

         WRITE(6,*)'Read tiled temperature'

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 081
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,fwork(:,ITYP))
         ENDDO

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 011
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,twork(:,ITYP))
         ENDDO

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99.,
     $                 TWORK,TS,FWORK,WORK)

      ENDIF

C     Snow

      key%TTT = 105
      key%ppp = 066
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,SN)

      IF (key%pos == -1 ) THEN

         WRITE(6,*)'Read tiled snow'

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 081
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,fwork(:,ITYP))
         ENDDO

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 066
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,twork(:,ITYP))
         ENDDO

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99.,
     $                 TWORK,SN,FWORK,WORK)

      ENDIF

      key%TTT = 105
      key%ppp = 083
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,Z0)

C     Total cloud cover

      key%TTT = 105
      key%ppp = 071
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

C     Visibility

      key%TTT = 105
      key%ppp = 020
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,vis)
      IF (key%pos == -1 ) vis=-99.

C     READ LSM
      key%TTT = 105
      key%ppp = 081
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,fmask)
      MASK = (fmask >= land_limit ) 





C
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
 1000 CONTINUE
      CALL PBCLOSE(LUNARC,IERR)
C
C-----------------------------------------------------------------------
C
C*      7.0 EXTRACT DDR INFORMATION
C
C
      AFULL = glist%afull
      BFULL = glist%bfull

      ahalf(nlev+1) = 0.0
      bhalf(nlev+1) = 1.0
c
      do ilev=nlev,1,-1
         ahalf(ilev) = 2.0*afull(ilev) - ahalf(ilev+1)
         bhalf(ilev) = 2.0*bfull(ilev) - bhalf(ilev+1)
      end do

c
C-----------------------------------------------------------------------
C

      RETURN
      END
