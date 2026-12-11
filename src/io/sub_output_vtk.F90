! VTK形式の解析結果出力
module mod_sph_output
  implicit none
  
  type bindata1
    union
      map
        integer(1) :: int  ! 整数
      end map
      map
        character(len=1) :: cha  ! 文字列
      end map
    end union
  end type
  
  type bindata4
    union
      map
        integer(4) :: int  ! 整数
      end map
      map
          real :: flt  ! 単精度実数
      end map
      map
        character(len=4) :: cha  ! 文字列
      end map
    end union
  end type
  
  type bindata8
    union
      map
        integer(8) :: int  ! 整数
      end map
      map
        double precision :: dbl  ! 倍精度実数
      end map
      map
        character(len=8) :: cha  ! 文字列
      end map
    end union
  end type

  contains

function convert_endian_i(i)

  implicit none
  
  ! 引数リスト
  integer, intent(in) :: i
  
  integer    :: convert_endian_i
  character(len=1) :: buffer_elem
  type(bindata4) :: buffer
  
  buffer%int= i
  buffer_elem= buffer%cha(1:1)
  buffer%cha(1:1)= buffer%cha(4:4)
  buffer%cha(4:4)= buffer_elem
  
  buffer_elem= buffer%cha(2:2)
  buffer%cha(2:2)= buffer%cha(3:3)
  buffer%cha(3:3)= buffer_elem
  
  convert_endian_i= buffer%int
  end
  
  function convert_endian_f(f)

  implicit none
  
  ! 引数リスト
  real, intent(in) :: f
  
  real :: convert_endian_f
  character(len=1) :: buffer_elem
  type(bindata4) :: buffer
  
  buffer%flt= f
  buffer_elem= buffer%cha(1:1)
  buffer%cha(1:1)= buffer%cha(4:4)
  buffer%cha(4:4)= buffer_elem
  
  buffer_elem= buffer%cha(2:2)
  buffer%cha(2:2)= buffer%cha(3:3)
  buffer%cha(3:3)= buffer_elem
  
  convert_endian_f= buffer%flt
  end
  
  function convert_endian_d(d)

  implicit none
  
  ! 引数リスト
  double precision, intent(in) :: d
  
  double precision :: convert_endian_d
  character(len=1) :: buffer_elem
  type(bindata8) :: buffer
  
  buffer%dbl= d
  buffer_elem= buffer%cha(1:1)
  buffer%cha(1:1)= buffer%cha(8:8)
  buffer%cha(8:8)= buffer_elem
  
  buffer_elem= buffer%cha(2:2)
  buffer%cha(2:2)= buffer%cha(7:7)
  buffer%cha(7:7)= buffer_elem
  
  buffer_elem= buffer%cha(3:3)
  buffer%cha(3:3)= buffer%cha(6:6)
  buffer%cha(6:6)= buffer_elem
  
  buffer_elem= buffer%cha(4:4)
  buffer%cha(4:4)= buffer%cha(5:5)
  buffer%cha(5:5)= buffer_elem
  
  convert_endian_d= buffer%dbl
end

! ==============================================================================
subroutine make_vtk_binary(nst)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_link
  implicit none
  
  integer, intent(in) :: nst  
  integer(4) :: i
  integer(4), parameter :: point_numbers= 1  ! 1 要素当たりの構成節点数は 1
  integer(4), parameter :: cell_type    = 1  ! セルタイプは, VTK_VERTEX
  character(len=35)    :: vtkname  ! ファイル名
  type(bindata1) :: sep  ! 改行
  integer(4), parameter :: fp= 9999
  
  ! バイナリデータを格納するためのデータバッファ
  ! 長さは, 粒子数の 3 倍あれば十分 (点要素を用い, かつテンソルを使用しない場合)
  integer(4)       :: data_buffer_i(1:3*n_particle)
  real             :: data_buffer_f(1:3*n_particle)
  double precision :: data_buffer_d(1:3*n_particle)
  ! 文字列バッファ
  character(len=512) :: str_buffer
  ! バイトオーダー変更の関数
  
  real :: f= 0.0
  double precision :: current_time
  double precision :: d= 0.0d0
  integer :: ios
  logical :: debug

  namelist/output/debug
  debug = .false.

  rewind(rf1); read(rf1, nml=output     , iostat=ios)
  if (ios /= 0)then ; write(*,*) 'Error reading namelist /output/'; stop;  endif

  current_time = dble(nst) * dt  ! 物理時刻 = 時間ステップ数 × 時間刻み
  sep%int= Z'0A'  ! 改行文字 (Line feed) の定義
  
  write(vtkname, '(a,I7.7,a)') './output_vtk/sph_',int(nst/output_interval),'.vtk'  ! 出力ファイル名
  open(fp, file= vtkname, status= 'replace', form= 'binary')
  
  write(str_buffer, '(A)') '# vtk DataFile Version 2.0'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//vtkname//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'BINARY'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'DATASET UNSTRUCTURED_GRID'//sep%cha
  if(len(trim(str_buffer)) .ge. 512) then
    write(6, *) '!!! Too long string in begining of *.vtk !!!'
    stop
  endif
  write(fp) trim(str_buffer)

! === フィールドデータ =========================================================
  write(str_buffer, '(A)') 'FIELD_DATA FieldData 2'//sep%cha
  
  write(fp) trim(str_buffer)
  write(str_buffer, '(A)') 'CURRENT_CYCLE 1 1 int'//sep%cha
  write(fp) trim(str_buffer)
  write(fp) convert_endian_i(nst)
  
  write(str_buffer, '(A)') 'CURRENT_TIME 1 1 double'//sep%cha
  write(fp) trim(str_buffer)
  write(fp) convert_endian_d(current_time)

! === 要素データ =========================================================
  write(str_buffer, '((A), (I8), (A))') 'POINTS ', n_particle, ' float'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(3*i-2)= convert_endian_f(sngl(xyz_comp(1,i)))  ! 座標
      data_buffer_f(3*i-1)= convert_endian_f(sngl(xyz_comp(2,i)))
      data_buffer_f(3*i  )= convert_endian_f(sngl(xyz_comp(3,i)))
    enddo
  write(fp) data_buffer_f(1:3*n_particle)  ! 書き込むべきデータ数 = (1 粒子あたり 3 つ) x (粒子数)
  
  write(str_buffer, '((A), (I8), (I8), (A))') 'CELLS ', n_particle, 2*n_particle, sep%cha
  write(fp) trim(str_buffer)
  do i= 1, n_particle
    data_buffer_i(2*i-1)= convert_endian_i(point_numbers)
    ! Fortran の粒子番号は 1 から始まるが, ParaView の節点番号は 0 から始まる
    data_buffer_i(2*i  )= convert_endian_i(i- 1)
  enddo
  write(fp) data_buffer_i(1:2*n_particle)
  
  write(str_buffer, '((A), (I8), (A))') 'CELL_TYPES ', n_particle, sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(2*i)= convert_endian_i(cell_type)
    enddo
  write(fp) data_buffer_i(1:n_particle)

! === スカラーデータ ==========================================================
  write(str_buffer, '((A), (I8), (A))') 'POINT_DATA ', n_particle, sep%cha
  write(fp) trim(str_buffer)
! --- 整数型 ------------------------------------------------------------------
  write(str_buffer, '(A)') 'SCALARS ParticleID int'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(i)= convert_endian_i(particle_id_orig(i))
    enddo
  write(fp) data_buffer_i(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS MaterialID int'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(i)= convert_endian_i(mpn(i))
    enddo
  write(fp) data_buffer_i(1:n_particle)

  if(debug) then
    write(str_buffer, '(A)') 'SCALARS BC_Pressure int'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_i(i)= convert_endian_i(bc_p(i))
      enddo
    write(fp) data_buffer_i(1:n_particle)

    write(str_buffer, '(A)') 'SCALARS BC_Velocity int'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_i(i)= convert_endian_i(bc_v(i))
      enddo
    write(fp) data_buffer_i(1:n_particle)
  endif

! --- 実数型 ----------------------------------------------------------------
  write(str_buffer, '(A)') 'SCALARS Pressure float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(p(i)/10.d0))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Div_vstar float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(div_v(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  if(debug) then
    write(str_buffer, '(A)') 'SCALARS Density float'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(i)= convert_endian_f(sngl(densn(i)))
      enddo
    write(fp) data_buffer_f(1:n_particle)

    write(str_buffer, '(A)') 'SCALARS Wall_SDF float'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(i)= convert_endian_f(sngl(wall_sdf(i)))
      enddo
    write(fp) data_buffer_f(1:n_particle)
  endif
  
  write(str_buffer, '(A)') 'SCALARS Monitor float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(monitor(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)
! === ベクトルデータ ==========================================================

  write(str_buffer, '(A)') 'VECTORS Velocity float'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(3*i-2)= convert_endian_f(sngl(vel(1,i)))
      data_buffer_f(3*i-1)= convert_endian_f(sngl(vel(2,i)))
      data_buffer_f(3*i  )= convert_endian_f(sngl(vel(3,i)))
    enddo
  write(fp) data_buffer_f(1:3*n_particle)

  if(debug) then

    write(str_buffer, '(A)') 'VECTORS Pnorm float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(pnorm(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(pnorm(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(pnorm(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_viscous float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_visc(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_visc(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_visc(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_advec float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_advec(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_advec(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_advec(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_gradP float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        if(mpn(i).eq.MPN_FLUID)then
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_pres(1,i)+acc_body(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_pres(2,i)+acc_body(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_pres(3,i)+acc_body(3,i)))
        else
        data_buffer_f(3*i-2)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i  )= convert_endian_f(sngl(0.d0))
        endif
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_total float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        if(mpn(i).eq.MPN_FLUID)then
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_pres(1,i)+acc_visc(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_pres(2,i)+acc_visc(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_pres(3,i)+acc_visc(3,i)))
        else
        data_buffer_f(3*i-2)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i  )= convert_endian_f(sngl(0.d0))
        endif
      enddo
    write(fp) data_buffer_f(1:3*n_particle)
  endif

  flush(fp)
  close(fp)

return
end subroutine make_vtk_binary
! ==============================================================================

! ==============================================================================
subroutine make_vtk_binary_glb(nst)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_link
  implicit none
  
  integer, intent(in) :: nst  
  integer(4) :: i
  integer(4), parameter :: point_numbers= 1  ! 1 要素当たりの構成節点数は 1
  integer(4), parameter :: cell_type    = 1  ! セルタイプは, VTK_VERTEX
  character(len=35)    :: vtkname  ! ファイル名
  type(bindata1) :: sep  ! 改行
  integer(4), parameter :: fp= 9999
  
  ! バイナリデータを格納するためのデータバッファ
  ! 長さは, 粒子数の 3 倍あれば十分 (点要素を用い, かつテンソルを使用しない場合)
  integer(4)       :: data_buffer_i(1:3*n_particle)
  real             :: data_buffer_f(1:3*n_particle)
  double precision :: data_buffer_d(1:3*n_particle)
  ! 文字列バッファ
  character(len=512) :: str_buffer
  ! バイトオーダー変更の関数
  
  real :: f= 0.0
  double precision :: current_time
  double precision :: d= 0.0d0
  integer :: ios
  logical :: debug

  namelist/output/debug

  debug = .false.

  rewind(rf1); read(rf1, nml=output     , iostat=ios)
  if (ios /= 0)then ; write(*,*) 'Error reading namelist /output/'; stop;  endif

  current_time = dble(nst) * dt  ! 物理時刻 = 時間ステップ数 × 時間刻み
  sep%int= Z'0A'  ! 改行文字 (Line feed) の定義
  
  write(vtkname, '(a,I7.7,a)') './output_vtk/glb_',int(nst/output_interval),'.vtk'  ! 出力ファイル名
  open(fp, file= vtkname, status= 'replace', form= 'binary')
  
  write(str_buffer, '(A)') '# vtk DataFile Version 2.0'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//vtkname//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'BINARY'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'DATASET UNSTRUCTURED_GRID'//sep%cha
  if(len(trim(str_buffer)) .ge. 512) then
    write(6, *) '!!! Too long string in begining of *.vtk !!!'
    stop
  endif
  write(fp) trim(str_buffer)

! === フィールドデータ =========================================================
  write(str_buffer, '(A)') 'FIELD_DATA FieldData 2'//sep%cha
  
  write(fp) trim(str_buffer)
  write(str_buffer, '(A)') 'CURRENT_CYCLE 1 1 int'//sep%cha
  write(fp) trim(str_buffer)
  write(fp) convert_endian_i(nst)
  
  write(str_buffer, '(A)') 'CURRENT_TIME 1 1 double'//sep%cha
  write(fp) trim(str_buffer)
  write(fp) convert_endian_d(current_time)

! === 要素データ =========================================================
  write(str_buffer, '((A), (I8), (A))') 'POINTS ', n_particle, ' float'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(3*i-2)= convert_endian_f(sngl(xyz_phys(1,i)))  ! 座標
      data_buffer_f(3*i-1)= convert_endian_f(sngl(xyz_phys(2,i)))
      data_buffer_f(3*i  )= convert_endian_f(sngl(xyz_phys(3,i)))
    enddo
  write(fp) data_buffer_f(1:3*n_particle)  ! 書き込むべきデータ数 = (1 粒子あたり 3 つ) x (粒子数)
  
  write(str_buffer, '((A), (I8), (I8), (A))') 'CELLS ', n_particle, 2*n_particle, sep%cha
  write(fp) trim(str_buffer)
  do i= 1, n_particle
    data_buffer_i(2*i-1)= convert_endian_i(point_numbers)
    ! Fortran の粒子番号は 1 から始まるが, ParaView の節点番号は 0 から始まる
    data_buffer_i(2*i  )= convert_endian_i(i- 1)
  enddo
  write(fp) data_buffer_i(1:2*n_particle)
  
  write(str_buffer, '((A), (I8), (A))') 'CELL_TYPES ', n_particle, sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(2*i)= convert_endian_i(cell_type)
    enddo
  write(fp) data_buffer_i(1:n_particle)

! === スカラーデータ ==========================================================
  write(str_buffer, '((A), (I8), (A))') 'POINT_DATA ', n_particle, sep%cha
  write(fp) trim(str_buffer)
! --- 整数型 ------------------------------------------------------------------
  write(str_buffer, '(A)') 'SCALARS ParticleID int'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(i)= convert_endian_i(particle_id_orig(i))
    enddo
  write(fp) data_buffer_i(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS MaterialID int'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(i)= convert_endian_i(mpn(i))
    enddo
  write(fp) data_buffer_i(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Flag_np int'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_i(i)= convert_endian_i(flag_np(i))
    enddo
  write(fp) data_buffer_i(1:n_particle)

  if(debug) then
    write(str_buffer, '(A)') 'SCALARS BC_Pressure int'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_i(i)= convert_endian_i(bc_p(i))
      enddo
    write(fp) data_buffer_i(1:n_particle)

    write(str_buffer, '(A)') 'SCALARS BC_Velocity int'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_i(i)= convert_endian_i(bc_v(i))
      enddo
    write(fp) data_buffer_i(1:n_particle)

    write(str_buffer, '(A)') 'SCALARS Npres int'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_i(i)= convert_endian_i(ppe_row_type(i))
      enddo
    write(fp) data_buffer_i(1:n_particle)
  endif
! --- 実数型 ----------------------------------------------------------------
  write(str_buffer, '(A)') 'SCALARS Pressure float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(p(i)/10.d0))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Alpha_mppde float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(alpha_mppde(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  if(debug) then
    write(str_buffer, '(A)') 'SCALARS Density float'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(i)= convert_endian_f(sngl(densn(i)))
      enddo
    write(fp) data_buffer_f(1:n_particle)
  endif

  write(str_buffer, '(A)') 'SCALARS Monitor float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(monitor(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Min_length float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(spacing_min_ratio(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Pe float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(Pe(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Theta float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(theta_uw(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Max_length float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(spacing_max_ratio(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Hessian float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(hessian_norm(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)

  write(str_buffer, '(A)') 'SCALARS Ave_length float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(spacing_eq_ratio(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)
  
  if(debug) then

    write(str_buffer, '(A)') 'SCALARS DetJ float'//sep%cha
    write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(i)= convert_endian_f(sngl(detJ(i)))
      enddo
    write(fp) data_buffer_f(1:n_particle)
  endif

  write(str_buffer, '(A)') 'SCALARS Div_vstar float'//sep%cha
  write(str_buffer, '(A)') trim(str_buffer)//'LOOKUP_TABLE default'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(i)= convert_endian_f(sngl(div_v(i)))
    enddo
  write(fp) data_buffer_f(1:n_particle)
! === ベクトルデータ ==========================================================

  write(str_buffer, '(A)') 'VECTORS Velocity float'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(3*i-2)= convert_endian_f(sngl(vel(1,i)))
      data_buffer_f(3*i-1)= convert_endian_f(sngl(vel(2,i)))
      data_buffer_f(3*i  )= convert_endian_f(sngl(vel(3,i)))
    enddo
  write(fp) data_buffer_f(1:3*n_particle)

  if(debug) then
    write(str_buffer, '(A)') 'VECTORS RHS_MPPDE float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(rhs_out(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(rhs_out(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(rhs_out(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)
  endif

  write(str_buffer, '(A)') 'VECTORS Velocity_MPPDE float'//sep%cha
  write(fp) trim(str_buffer)
    do i= 1, n_particle
      data_buffer_f(3*i-2)= convert_endian_f(sngl(vel_ale(1,i)))
      data_buffer_f(3*i-1)= convert_endian_f(sngl(vel_ale(2,i)))
      data_buffer_f(3*i  )= convert_endian_f(sngl(vel_ale(3,i)))
    enddo
  write(fp) data_buffer_f(1:3*n_particle)

  if(debug) then

    write(str_buffer, '(A)') 'VECTORS Pnorm float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(pnorm(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(pnorm(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(pnorm(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_viscous float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_visc(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_visc(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_visc(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_advec float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_advec(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_advec(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_advec(3,i)))
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_gradP float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        if(mpn(i).eq.MPN_FLUID)then
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_pres(1,i)+acc_body(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_pres(2,i)+acc_body(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_pres(3,i)+acc_body(3,i)))
        else
        data_buffer_f(3*i-2)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i  )= convert_endian_f(sngl(0.d0))
        endif
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

    write(str_buffer, '(A)') 'VECTORS Force_total float'//sep%cha
    write(fp) trim(str_buffer)
      do i= 1, n_particle
        if(mpn(i).eq.MPN_FLUID)then
        data_buffer_f(3*i-2)= convert_endian_f(sngl(acc_pres(1,i)+acc_visc(1,i)))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(acc_pres(2,i)+acc_visc(2,i)))
        data_buffer_f(3*i  )= convert_endian_f(sngl(acc_pres(3,i)+acc_visc(3,i)))
        else
        data_buffer_f(3*i-2)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i-1)= convert_endian_f(sngl(0.d0))
        data_buffer_f(3*i  )= convert_endian_f(sngl(0.d0))
        endif
      enddo
    write(fp) data_buffer_f(1:3*n_particle)

  endif

  flush(fp)
  close(fp)

return
end subroutine make_vtk_binary_glb
! ==============================================================================

end module mod_sph_output
