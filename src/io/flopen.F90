! 入出力ファイルの開閉
module mod_sph_flopen
  implicit none
contains

subroutine put_fio
  use glb_fio

  rf1 = 10  ! 計算条件ファイルの装置番号
  rf2 = 11  ! 粒子座標ファイルの装置番号
  rf3 = 12

  wf1 = 22
  wf3 = 23
  wf4 = 91
  wf5 = 24
  wf8 = 25
  wf9 = 26
  wf7 = 27
end subroutine put_fio

subroutine flopen
  use glb_fio
  implicit none

  call put_fio

  open(rf1,file='input_file.in')
  open(rf2,file='input_xyz.dat')

end subroutine flopen

subroutine flclose
  use glb_fio

  close(rf1)
  close(rf2)
  close(rf3)

end subroutine flclose

end module mod_sph_flopen
