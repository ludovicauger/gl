c Library:phys $RCSfile: TABDEF.f,v $, $Revision: 1.3 $
c checked in by $Author: ColinJones $ at $Date: 2004/06/28 07:33:10 $
c $State: Exp $, $Locker:  $
c $Log: TABDEF.f,v $
c Revision 1.3  2004/06/28 07:33:10  ColinJones
c (HIRLAM version 6.3.3)
c Transition of esat over ice/water now between 0 and -23 (was -15)
c
c Revision 1.2  2003/06/02 07:08:29  CFortelius
c (HIRLAM version 6.1.1)
c Saturation vapour pressure with respect to water and ice added
c
c Revision 1.1  1996/10/16 15:08:33  GCats
c Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
c
C<A NAME="header">
      subroutine tabdef
c
c     give values to table for saturation pressure and for d(es)/dt
c--------------------------------------------------------------------

      INTEGER, PARAMETER :: JPI_9 = SELECTED_INT_KIND(9)
      INTEGER, PARAMETER :: JPR_13= SELECTED_REAL_KIND(13,300)

      real(KIND=JPR_13) xndegr
      integer(KIND=JPI_9) nstart,nstop
c
      parameter (xndegr=100._JPR_13,nstart=1316_JPI_9,
     +nstop=37316_JPI_9)
c
      real(KIND=JPR_13) estab,destab,estabw,destabw,estabi,destabi
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop)
     +,estabw(nstart:nstop),destabw(nstart:nstop),
     +estabi(nstart:nstop),destabi(nstart:nstop)

c
c
c--------------------------------------------------------------------
c
      integer(KIND=JPI_9) jk
      real(KIND=JPR_13) zdiv,ztemp
c
c-------------------------------------------------------------------
c
c define saturation pressure function to make vectorisation possible
c      Gerard Cats  KNMI    24 September 1992
c
      real(KIND=JPR_13) esatw,desdtw,esati,desdti,esat,desdt
      real(KIND=JPR_13) tt,zc2,zc4,zes
      real(KIND=JPR_13) c1es,c2es,c2is,c3es,c4es,c4is

c     constants used in saturation vapour pressure calculations

      parameter (
     ,    c1es=610.78_JPR_13,
     ,    c2es=17.269_JPR_13,
     ,    c2is=21.875_JPR_13,
     ,    c3es=273.16_JPR_13,
     ,    c4es=35.86_JPR_13,
     ,    c4is=7.66_JPR_13
     +)
c
      zc2(tt)=c2is + min(1._JPR_13,max(0._JPR_13,(tt-c3es+23._JPR_13)/
     + 23._JPR_13))*( c2es-c2is )
      zc4(tt)=c4is + min(1._JPR_13,max(0._JPR_13,(tt-c3es+23._JPR_13)/
     + 23._JPR_13))*( c4es-c4is )

      esatw(tt)=c1es*exp(c2es*(tt-c3es)/(tt-c4es))
      esati(tt)=c1es*exp(c2is*(tt-c3es)/(tt-c4is))

      zes(tt)=zc2(tt)*(tt-c3es)/(tt-zc4(tt))
      esat(tt)=c1es*exp(zes(tt))
      desdt(tt)=c1es*exp(zes(tt))*zc2(tt)*(c3es-zc4(tt))/(tt-zc4(tt))**2

      desdtw(tt)=  ! pure saturation pressure over water
     +c1es*exp(c2es*(tt-c3es)/(tt-c4es))*c2es*(c3es-c4es)/(tt-c4es)**2
      desdti(tt)=  ! pure saturation pressure over ice (Has no
                   ! meaning for T > 0 C)
     +c1es*exp(c2is*(tt-c3es)/(tt-c4is))*c2is*(c3es-c4is)/(tt-c4is)**2
c
c-----------------------------------------------------------------------
c
      zdiv = 1./xndegr
c
      do jk=nstart,nstop
         ztemp = REAL(jk,KIND=JPR_13)*zdiv
         estab(jk) = esat(ztemp)
         destab(jk) = desdt(ztemp)

         if( ztemp.lt.36_JPR_13)then
C           Avoid division by zero in tt-c4is or tt-c4es :
            estabw(jk) = 0._JPR_13
            destabw(jk) = 0._JPR_13

            estabi(jk) = 0._JPR_13
            destabi(jk) = 0._JPR_13
         else

            estabw(jk) = esatw(ztemp)
            destabw(jk) = desdtw(ztemp)

            estabi(jk) = esati(ztemp)
            destabi(jk) = desdti(ztemp)
         endif

         if (ztemp.gt.273.15_JPR_13) then
c           Avoid ice calculation above freezing level:
            estabi(jk) = esatw(ztemp)
            destabi(jk) = desdtw(ztemp)
         endif

      end do
c
c-----------------------------------------------------------------------
c
      return
      end
