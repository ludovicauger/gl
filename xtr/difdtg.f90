INTEGER(kind=jpib) FUNCTION difdtg(kd1,kt1,kd2,kt2)

  !     RETURNS 'DISTANCE' IN seconds
  !     FROM START date/time (yyyymmdd, hhmmss, resp.) to final

  use glkind, only: jpim,jpib
  implicit none

  integer :: kd1,kt1,kd2,kt2

  integer(kind=jpim) ih1,ir,ih2,im1,is1,im2,is2
  integer(kind=jpim),external :: idat2c
  integer(kind=jpib) numh

  ih1=kt1/10000
  ir =kt1-ih1*10000
  im1=ir/100
  is1=ir-im1*100
  ih2=kt2/10000
  ir =kt2-ih2*10000
  im2=ir/100
  is2=ir-im2*100
  numh = (idat2c(kd2)-idat2c(kd1))*24
  difdtg=numh*3600 + (ih2-ih1)*3600 + (im2-im1)*60 + (is2-is1)
END FUNCTION difdtg
