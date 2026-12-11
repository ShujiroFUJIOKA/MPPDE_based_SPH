! LU分解による局所線形方程式の求解
module inverse_module
  implicit none
  
contains
  
subroutine matrix_inverse(n,a,info_out)

implicit none

integer :: n, lda, lwork, info
integer :: info_out

real(8) :: a(n,n)
integer :: ipiv(n)
real(8),allocatable :: work(:)

lda = n
lwork = 64*n
allocate( work(lwork))

info_out = 0

  call dgetrf(n, n, a, lda, ipiv, info)  ! 係数行列AのLU分解

  if (info < 0) then
    info_out = -1
  elseif (info > 0) then
    info_out = 1
  endif

  call dgetri(n, a, lda, ipiv, work, lwork, info)  ! 逆行列A^{-1}の計算

  if (info < 0) then
    info_out = -2
  elseif (info > 0) then
    info_out = 2
  endif

  deallocate( work)

  return
end subroutine matrix_inverse
! ===============================================================
! 右側逆行列積（matrix_solve_right）：
! 逆行列を明示生成せず X = H * inv(A) を計算する．
! A^T * Y = H^T を求解し，X = Y^T とする．

! 注意事項：
! - AはLU分解結果で上書きされる．
! - 元のAが必要な場合はmatrix_solve_right_keepAを使用する．
! ===============================================================
subroutine matrix_solve_right(n, A, H, X, info_out)
  implicit none
  integer, intent(in) :: n
  real(8), intent(inout) :: A(n,n)  ! LU分解結果で上書き
  real(8), intent(in)    :: H(n,n)
  real(8), intent(out)   :: X(n,n)
  integer, intent(out)   :: info_out

  integer :: ipiv(n), info
  real(8) :: Y(n,n)

  ! A^T * Y = H^T を求解し，X = Y^T とする．
  Y = transpose(H)

  call dgetrf(n, n, A, n, ipiv, info)
  if (info /= 0) then
    X = 0.d0
    info_out = info
    return
  end if

  call dgetrs('T', n, n, A, n, ipiv, Y, n, info)
  if (info /= 0) then
    X = 0.d0
    info_out = info
    return
  end if

  X = transpose(Y)

  info_out = 0
end subroutine matrix_solve_right

! ===============================================================
! 入力行列を保持する右側逆行列積：
! Aのコピーを分解し，元のAを保持する．
! ===============================================================
subroutine matrix_solve_right_keepA(n, A, H, X, info_out)
  implicit none
  integer, intent(in) :: n
  real(8), intent(in)  :: A(n,n)  ! 入力行列を保持
  real(8), intent(in)  :: H(n,n)
  real(8), intent(out) :: X(n,n)
  integer, intent(out) :: info_out

  real(8) :: Acopy(n,n)

  Acopy = A
  call matrix_solve_right(n, Acopy, H, X, info_out)

end subroutine matrix_solve_right_keepA
end module inverse_module
