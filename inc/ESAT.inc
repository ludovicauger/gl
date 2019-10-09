! Statement functions for saturation tables

      real(kind=jprb) esat,tt
      real(kind=jprb) esatw,desdtw,esati,desdti,desdt
!
      esat(tt)=estab(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
      esatw(tt)=estabw(nint(xndegr*tt))
      desdtw(tt)=destabw(nint(xndegr*tt))
      esati(tt)=estabi(nint(xndegr*tt))
      desdti(tt)=destabi(nint(xndegr*tt))

