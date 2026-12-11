! 小規模行列・ベクトルの共通演算
module matmul_module
  ! 高頻度演算用の実装：
  ! - サブルーチン形式のみ（割付可能な関数結果なし）
  ! - 演算内部でALLOCATEを使用しない．
  ! - 近傍粒子相互作用などの内側ループ向け．

  implicit none
  private
  public :: add_kron_product, add_kron_pair, add_diagonal_blocks
  public :: matvec_mul, matmat_mul, tensor_product, cross_product, mat_det

contains

  ! =========================================================
  ! 行列・ベクトル積： y = A*x
  ! =========================================================
  pure subroutine matvec_mul(A, x, y)
    implicit none
    real(8), intent(in)  :: A(:,:)
    real(8), intent(in)  :: x(:)
    real(8), intent(out) :: y(:)
    integer :: m, n
    integer :: i, j

    m = size(A,1)
    n = size(A,2)

#ifdef MATMUL_DEBUG
    if (n /= size(x)) error stop "WRONG SIZE (MATVEC): size(A,2) /= size(x)"
    if (m /= size(y)) error stop "WRONG SIZE (MATVEC): size(A,1) /= size(y)"
#endif

    y = 0.0d0
    do i = 1, m
      do j = 1, n
        y(i) = y(i) + A(i,j) * x(j)
      end do
    end do
  end subroutine matvec_mul

  ! =========================================================
  ! 行列積： C = A*B
  ! =========================================================
  pure subroutine matmat_mul(A, B, C)
    implicit none
    real(8), intent(in)  :: A(:,:)
    real(8), intent(in)  :: B(:,:)
    real(8), intent(out) :: C(:,:)
    integer :: l, m, n
    integer :: i, j, k

    l = size(A,1)
    m = size(A,2)
    n = size(B,2)

#ifdef MATMUL_DEBUG
    if (m /= size(B,1)) error stop "WRONG SIZE (MATMAT): size(A,2) /= size(B,1)"
    if (l /= size(C,1)) error stop "WRONG SIZE (MATMAT): size(C,1) /= size(A,1)"
    if (n /= size(C,2)) error stop "WRONG SIZE (MATMAT): size(C,2) /= size(B,2)"
#endif

    C = 0.0d0
    do j = 1, n
      do k = 1, m
        C(:,j) = C(:,j) + A(:,k) * B(k,j)
      end do
    end do
  end subroutine matmat_mul

  ! =========================================================
  ! テンソル積： A(i,j) = x(i)*y(j)
  ! =========================================================
  pure subroutine tensor_product(x, y, A)
    implicit none
    real(8), intent(in)  :: x(:)
    real(8), intent(in)  :: y(:)
    real(8), intent(out) :: A(:,:)
    integer :: m, n
    integer :: i, j

    m = size(x)
    n = size(y)

#ifdef MATMUL_DEBUG
    if (size(A,1) /= m .or. size(A,2) /= n) error stop "WRONG SIZE (TENSOR): size(A) mismatch"
#endif

    do i = 1, m
      do j = 1, n
        A(i,j) = x(i) * y(j)
      end do
    end do
  end subroutine tensor_product

  ! =========================================================
  ! 外積（3次元）： z = x × y
  ! =========================================================
  pure subroutine cross_product(x, y, z)
    implicit none
    real(8), intent(in)  :: x(3)
    real(8), intent(in)  :: y(3)
    real(8), intent(out) :: z(3)

    z(1) = x(2)*y(3) - x(3)*y(2)
    z(2) = x(3)*y(1) - x(1)*y(3)
    z(3) = x(1)*y(2) - x(2)*y(1)
  end subroutine cross_product

  ! =========================================================
  ! 外積（3次元）： z = x × y
  ! =========================================================
  pure subroutine mat_det(n, A, det)
    implicit none
    integer, intent(in)  :: n
    real(8), intent(in)  :: A(n,n)
    real(8), intent(out) :: det

    if(n.eq.3)then
      det =  A(1,1)*A(2,2)*A(3,3) &
            +A(2,1)*A(3,2)*A(1,3) &
            +A(3,1)*A(1,2)*A(2,3) &
            -A(1,1)*A(3,2)*A(2,3) &
            -A(3,1)*A(2,2)*A(1,3) &
            -A(2,1)*A(1,2)*A(3,3) 
    elseif(n.eq.2)then 
      det = A(1,1)*A(2,2)-A(1,2)*A(2,1)      
    endif
  end subroutine mat_det

  ! Kronecker積を明示生成せず C += coef * (A kron B) を計算する．
  pure subroutine add_kron_product(A, B, coef, C)
    real(8), intent(in) :: A(:,:), B(:,:), coef
    real(8), intent(inout) :: C(:,:)
    integer :: l,m,ns1,ne1,ns2,ne2,nr,nc
    nr = size(B,1); nc = size(B,2)
    do l = 1,size(A,1)
      ns1 = (l-1)*nr+1; ne1 = l*nr
      do m = 1,size(A,2)
        ns2 = (m-1)*nc+1; ne2 = m*nc
        C(ns1:ne1,ns2:ne2) = C(ns1:ne1,ns2:ne2) + coef*A(l,m)*B
      enddo
    enddo
  end subroutine add_kron_product

  ! 法線・接線方向の寄与をまとめて加算し，元の演算順序を維持する．
  pure subroutine add_kron_pair(A, B, D, E, coef, C)
    real(8), intent(in) :: A(:,:), B(:,:), D(:,:), E(:,:), coef
    real(8), intent(inout) :: C(:,:)
    integer :: l,m,ns1,ne1,ns2,ne2,nr,nc
    nr = size(B,1); nc = size(B,2)
    do l = 1,size(A,1)
      ns1 = (l-1)*nr+1; ne1 = l*nr
      do m = 1,size(A,2)
        ns2 = (m-1)*nc+1; ne2 = m*nc
        C(ns1:ne1,ns2:ne2) = C(ns1:ne1,ns2:ne2) + coef*(A(l,m)*B + D(l,m)*E)
      enddo
    enddo
  end subroutine add_kron_pair

  ! 対角ブロックへの加算：C += coef * (I kron B)
  pure subroutine add_diagonal_blocks(B, coef, nblock, C)
    real(8), intent(in) :: B(:,:), coef
    integer, intent(in) :: nblock
    real(8), intent(inout) :: C(:,:)
    integer :: n,ns,ne,nr,nc,cs,ce
    nr = size(B,1); nc = size(B,2)
    do n = 1,nblock
      ns = (n-1)*nr+1; ne = n*nr
      cs = (n-1)*nc+1; ce = n*nc
      C(ns:ne,cs:ce) = C(ns:ne,cs:ce) + coef*B
    enddo
  end subroutine add_diagonal_blocks

end module matmul_module
