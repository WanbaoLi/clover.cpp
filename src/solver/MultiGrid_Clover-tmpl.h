#ifdef __AVX512F__
#include <immintrin.h>
#endif
/*!
    @file    MultiGrid_Clover-tmpl.h
    @brief   Clover 费米子的多重网格操作（模板版本）
    @author  KANAMORI Issaku (kanamori)
*/

#include "runtime/randomNumberManager.h"
#include "runtime/randomNumbers_Mseries.h"
#include "runtime/timer.h"

namespace {
// 省内存实现：不需要场的临时工作数组
template <typename INDEX, typename AFIELD>
void gramschmidt_in_block_impl(std::vector<AFIELD> &v, AFopr<AFIELD> *afopr,
                               const INDEX &block_index, AFIELD &tmp1, AFIELD &tmp2,
                               typename AFIELD::real_t *block_norm,
                               typename AFIELD::complex_t *block_prod) {
    typedef typename AFIELD::real_t real_t;
    typedef typename AFIELD::complex_t complex_t;

    vout.detailed(
        "gramschimdt_in_block, called (general version with smaller memory): size of(real_t)=%d\n",
        sizeof(real_t));

#ifdef DEBUG_GS
    {
        double norm2 = v[0].norm2();
        vout.detailed("initial: n2[0]=%e\n", norm2);
    }
#endif

    int nvector = v.size();

    int coarse_nvol = block_index.coarse_nvol();
    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, coarse_nvol);

    // 使 j < i 时 <v[j]|v[i]> = 0
    for (int i = 0; i < nvector; i++) {
        // vout.general("i = %d  norm2 = %f\n", i, v[i].norm2());

#pragma omp barrier

        // 细格点上的线性代数运算
        copy(tmp1, v[i]);
#pragma omp barrier

        afopr->mult_gm5(tmp2, v[i]);

        axpy(tmp1, real_t(1.0), tmp2);  // tmp1  = (1 + gm5) v[i]
        axpy(v[i], real_t(-1.0), tmp2); // v[i] := (1 - gm5) v[i]
#pragma omp barrier                     // 细格点上的操作完成

        // 分块线性代数运算
        // ch=-1
        for (int j = 0; j < i; j++) {
            // P|v[i]> := P|v[i]> -  |v[j]> <v[j]|P|v[i]>
            block_dotc(block_prod, v[j], v[i], block_index);
            block_axpy(v[i], block_prod, v[j], real_t(-1.0), block_index);
        }
#pragma omp barrier // 块上的操作完成

        // 归一化
        // 细格点上的线性代数运算
        afopr->mult_gm5(tmp2, v[i]);
        axpy(v[i], real_t(-1.0), tmp2); // 作用 P(-)
#pragma omp barrier                     // 细格点上的操作完成

        // 分块线性代数运算
        block_norm2(block_norm, v[i], block_index);
#pragma omp barrier // 块上的操作完成

        for (int k = is; k < ns; k++) {
            double n2 = block_norm[k];
            block_norm[k] = 1.0 / sqrt(n2);
        }
#pragma omp barrier

        block_scal(v[i], block_norm, block_index);

        // ch=+1
        for (int j = 0; j < i; ++j) {
            // |Pv[i]> := |Pv[i]> - |v[j]> <v[j]|Pv[i]>
            block_dotc(block_prod, v[j], tmp1, block_index);
            block_axpy(tmp1, block_prod, v[j], real_t(-1.0), block_index);
        }
#pragma omp barrier // 块上的操作完成

        // 归一化

        // 细格点上的线性代数运算
        afopr->mult_gm5(tmp2, tmp1);
        axpy(tmp1, real_t(1.0), tmp2); // 作用 P
#pragma omp barrier                    // 细格点上的操作完成

        // 分块线性代数运算
        block_norm2(block_norm, tmp1, block_index);
#pragma omp barrier // 块上的操作完成

        for (int k = is; k < ns; ++k) {
            double n2 = block_norm[k];
            block_norm[k] = 1.0 / sqrt(n2);
        }
#pragma omp barrier

        // 合并两种手征
        block_axpy(v[i], block_norm, tmp1, real_t(1.0), block_index);
    } // i

#pragma omp barrier

#ifdef DEBUG
    {
        double norm2 = v[0].norm2();
        vout.detailed("  after Gramschmidt n2[0]=%e\n", norm2);
    }
#endif
}

template <typename INDEX, class AFIELD1, class AFIELD2>
void make_coarse_vector_impl(AFIELD1 &coarse_vector, const AFIELD2 &fine_vector,
                             const std::vector<AFIELD2> &testvectors, AFopr<AFIELD2> *afopr,
                             const INDEX &block_index, AFIELD2 &tmp1, AFIELD2 &tmp2,
                             typename AFIELD1::complex_t *inner_prod) {
#ifdef DEBUG
    vout.detailed("%s is called\n", __func__);
#endif
    typedef typename AFIELD1::complex_t complex_t;
    typedef typename AFIELD1::real_t real_t;

    const int num_vectors = testvectors.size();
    assert(coarse_vector.nin() == 4 * num_vectors); // 4：2 个复分量 × 2 种手征

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, block_index.coarse_nvol());
    int coarse_Nx = block_index.coarse_lattice_size(0);
    int coarse_Ny = block_index.coarse_lattice_size(1);
    int coarse_Nz = block_index.coarse_lattice_size(2);
    int coarse_Nt = block_index.coarse_lattice_size(3);
    AIndex_coarse_lex<real_t, AFIELD1::IMPL> index(coarse_Nx, coarse_Ny, coarse_Nz, coarse_Nt,
                                                   num_vectors, 2);

    for (int i = 0; i < num_vectors; i++) {
#pragma omp barrier

        // 细格点上的线性代数运算
        copy(tmp2, testvectors[i]);
        afopr->mult_gm5(tmp1, tmp2);
        axpy(tmp2, -1.0, tmp1);           // tmp2=(1-gm5)v[i]
        axpy(tmp1, +1.0, testvectors[i]); // tmp1=(1+gm5)v[i]

#pragma omp barrier

        // 分块线性代数运算

        // ch=-1
        block_dotc(inner_prod, tmp2, fine_vector, block_index);
        for (int block_id = is; block_id < ns; block_id++) {
            int index_re = index.idx_SPr(i, 0, block_id, 0);
            int index_im = index.idx_SPi(i, 0, block_id, 0);
            coarse_vector.set(index_re, 0.5 * real(inner_prod[block_id]));
            coarse_vector.set(index_im, 0.5 * imag(inner_prod[block_id]));
        }

        // ch=+1
        block_dotc(inner_prod, tmp1, fine_vector, block_index);
        for (int block_id = is; block_id < ns; block_id++) {
            int index_re = index.idx_SPr(i, 1, block_id, 0);
            int index_im = index.idx_SPi(i, 1, block_id, 0);
            coarse_vector.set(index_re, 0.5 * real(inner_prod[block_id]));
            coarse_vector.set(index_im, 0.5 * imag(inner_prod[block_id]));
        }
    } // i
#pragma omp barrier
}

template <typename INDEX, class AFIELD1, class AFIELD2>
void make_fine_vector_impl(AFIELD2 &fine_vector, const AFIELD1 &coarse_vector,
                           const std::vector<AFIELD2> &testvectors, AFopr<AFIELD2> *afopr,
                           const INDEX &block_index, AFIELD2 &tmp1, AFIELD2 &tmp2,
                           typename AFIELD1::complex_t *complex_array) {
#ifdef DEBUG
    vout.detailed("%s is called\n", __func__);
#endif

    typedef typename AFIELD1::complex_t complex_t;
    typedef typename AFIELD1::real_t real_t;

    const int num_vectors = testvectors.size();
    assert(coarse_vector.nin() == 4 * num_vectors); // 4：2 个复分量 × 2 种手征

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, block_index.coarse_nvol());
    int coarse_Nx = block_index.coarse_lattice_size(0);
    int coarse_Ny = block_index.coarse_lattice_size(1);
    int coarse_Nz = block_index.coarse_lattice_size(2);
    int coarse_Nt = block_index.coarse_lattice_size(3);
    AIndex_coarse_lex<real_t, AFIELD1::IMPL> index(coarse_Nx, coarse_Ny, coarse_Nz, coarse_Nt,
                                                   num_vectors, 2);

#pragma omp barrier

    // 细格点上的线性代数运算

    fine_vector.set(0.0);

    for (int i = 0; i < num_vectors; i++) {
        copy(tmp2, testvectors[i]);
        afopr->mult_gm5(tmp1, tmp2);
        axpy(tmp2, -1.0, tmp1);           // tmp2=(1-gm5)v[i]
        axpy(tmp1, +1.0, testvectors[i]); // tmp1=(1+gm5)v[i]

#pragma omp barrier

        // 分块线性代数运算
        for (int block_id = is; block_id < ns; block_id++) { // ch=-1
            int index_re = index.idx_SPr(i, 0, block_id, 0);
            int index_im = index.idx_SPi(i, 0, block_id, 0);
            real_t re = coarse_vector.cmp(index_re);
            real_t im = coarse_vector.cmp(index_im);
            complex_array[block_id] = complex_t(re, im);
        }
        block_axpy(fine_vector, &(complex_array[0]), tmp2, real_t(0.5), block_index);

        for (int block_id = is; block_id < ns; block_id++) { // ch=+1
            int index_re = index.idx_SPr(i, 1, block_id, 0);
            int index_im = index.idx_SPi(i, 1, block_id, 0);
            real_t re = coarse_vector.cmp(index_re);
            real_t im = coarse_vector.cmp(index_im);
            complex_array[block_id] = complex_t(re, im);
        }
        block_axpy(fine_vector, &(complex_array[0]), tmp1, real_t(0.5), block_index);
    } // i
}

template <class AFIELD>
void set_testvectors_impl_global(std::vector<AFIELD> &testvectors, AFopr<AFIELD> *afopr,
                                 Field &vec_tmp) {
    vout.detailed("using global random numbers for the initial testvectors\n");

    typedef typename AFIELD::real_t real_t;
    int nvec = testvectors.size();

    RandomNumbers *random = RandomNumberManager::getInstance();
    for (int i = 0; i < nvec; i++) {
        random->uniform_lex_global(vec_tmp);
        // #pragma omp parallel
        {
            if (afopr->needs_convert()) {
                if (i == 0) {
                    vout.detailed("convert in rep. required.\n");
                }
                afopr->convert(testvectors[i], vec_tmp);
            } else {
                if (i == 0) {
                    vout.detailed("convert in rep. not required.\n");
                }
                AIndex_lex<real_t, AFIELD::IMPL> index_f;
                convert(index_f, testvectors[i], vec_tmp);
            }
        } // OpenMP 并行区
#pragma omp barrier
    } // i
}

template <class AFIELD>
void set_testvectors_impl_global(std::vector<AFIELD> &testvectors, AFopr<AFIELD> *afopr) {
    std::string class_name = __func__;
    ThreadManager::assert_single_thread(class_name);

    int nin = testvectors[0].nin();
    size_t nvol = testvectors[0].nvol();
    Field vec_tmp(nin, nvol, 1);
#pragma omp parallel
    {
        set_testvectors_impl_global(testvectors, afopr, vec_tmp);
    }
}

template <class AFIELD>
void set_testvectors_impl_local(std::vector<AFIELD> &testvectors, AFopr<AFIELD> *afopr,
                                Field &vec_tmp) {
    vout.detailed("using local random numbers for the initial testvectors\n");

    typedef typename AFIELD::real_t real_t;

    int nvec = testvectors.size();
    int nin = testvectors[0].nin();
    size_t nvol = testvectors[0].nvol();
    assert(nin == vec_tmp.nin() && nvol == vec_tmp.nvol());
    {
        //      const int seed_base=13957039; // charged pion: 139.57039 MeV
        const int seed_base = 1395704; // 带电 π 介子：139.57039 MeV
        //      const int seed_base=493677; // charged Kaon: 493.677 MeV
        //      const int seed_base=1234567;
        int myrank = Communicator::nodeid();
        int is0, ns0, ith, nth;
        set_threadtask(ith, nth, is0, ns0, nvol);
        int seed = seed_base + nth * myrank + ith;
        RandomNumbers_Mseries random(seed);
        size_t is = is0 * nin;
        size_t ns = ns0 * nin;
        for (int i = 0; i < nvec; i++) {
            double *pv = vec_tmp.ptr(0);
            for (size_t s = is; s < ns; s++) {
                pv[s] = random.get();
            }
#pragma omp barrier
            if (afopr->needs_convert()) {
                if (i == 0) {
                    vout.detailed("convert in rep. required.\n");
                }
                afopr->convert(testvectors[i], vec_tmp);
            } else {
                if (i == 0) {
                    vout.detailed("convert in rep. not required.\n");
                }
                AIndex_lex<real_t, AFIELD::IMPL> index_f;
                convert(index_f, testvectors[i], vec_tmp);
            }
#pragma omp barrier
        } // i
    }
}

template <class AFIELD>
void set_testvectors_impl_local(std::vector<AFIELD> &testvectors, AFopr<AFIELD> *afopr) {
    std::string class_name = __func__;
    ThreadManager::assert_single_thread(class_name);

    int nin = testvectors[0].nin();
    size_t nvol = testvectors[0].nvol();
    Field vec_tmp(nin, nvol, 1);

#pragma omp parallel
    {
        set_testvectors_impl_local(testvectors, afopr, vec_tmp);
    }
}
} // 命名空间结束

template <class AFIELD1, class AFIELD2> void MultiGrid_Clover<AFIELD1, AFIELD2>::init_resources() {
    m_tmp1.reset(m_nin, m_fine_nvol, 1);
    m_tmp2.reset(m_nin, m_fine_nvol, 1);
    m_field_tmp.reset(m_nin, m_fine_nvol, 1);

    int coarse_nvol = m_block_index.coarse_nvol();
    m_real_array.resize(coarse_nvol);
    m_complex_array.resize(coarse_nvol);
    m_coarse_array.resize(coarse_nvol * 2 * m_nvec);
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::set_testvectors(const std::vector<AFIELD2> &w) {
    assert(w.size() == m_nvec);
    for (int ivec = 0; ivec < m_nvec; ++ivec) {
        copy(m_testvectors[ivec], w[ivec]);
    }
}

template <class AFIELD1, class AFIELD2> void MultiGrid_Clover<AFIELD1, AFIELD2>::set_testvectors() {
    Timer timer;
    timer.start();

    // set_testvectors_impl_global(m_testvectors, m_afopr_fine);
    set_testvectors_impl_local(m_testvectors, m_afopr_fine, m_field_tmp);

    timer.stop();
    double elapsed_time = timer.elapsed_sec();
    vout.detailed(m_vl, "%s: time for set_testvector = %e sec\n", class_name.c_str(), elapsed_time);
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::set_coarse_array(const AFIELD1 &coarse_vector) const

{
    typedef typename AFIELD1::real_t real_t;
    typedef typename AFIELD1::complex_t complex_t;

    const int coarse_nvol = m_block_index.coarse_nvol();
    const int num_vectors = m_testvectors.size();

    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);

    AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);

    int ith, nth, is_coarse, ns_coarse;
    set_threadtask(ith, nth, is_coarse, ns_coarse, coarse_nvol);

#pragma omp barrier

    for (int ivec = 0; ivec < num_vectors; ++ivec) {
        for (int block = is_coarse; block < ns_coarse; ++block) {
            int index_re1 = index_c.idx_SPr(ivec, 0, block, 0);
            int index_im1 = index_c.idx_SPi(ivec, 0, block, 0);
            real_t re1 = coarse_vector.cmp(index_re1);
            real_t im1 = coarse_vector.cmp(index_im1);

            int index_re2 = index_c.idx_SPr(ivec, 1, block, 0);
            int index_im2 = index_c.idx_SPi(ivec, 1, block, 0);
            real_t re2 = coarse_vector.cmp(index_re2);
            real_t im2 = coarse_vector.cmp(index_im2);

            // 实现 2
            //  |f> += cm (1-gm5)/2 |i> + cp (1+gm5)/2 |i>
            //       = (cm+cp) |i>/2  + (-cm+cp) gm5|i>/2
            //   cm=(re1,im1), cp=(re2,im2)
            m_coarse_array[block + coarse_nvol * (2 * ivec)] = complex_t(re2 + re1, im2 + im1);
            m_coarse_array[block + coarse_nvol * (2 * ivec + 1)] = complex_t(re2 - re1, im2 - im1);

            /*
                // impl-1
                m_coarse_array[block + coarse_nvol * (2*ivec)]
                                      = complex_t(re1, im1);
                m_coarse_array[block + coarse_nvol * (2*ivec+1)]
                                      = complex_t(re2, im2);
            */
        }
    }

#pragma omp barrier
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::set_coarse_vector(AFIELD1 &coarse_vector) const {
    typedef typename AFIELD1::real_t real_t;
    typedef typename AFIELD1::complex_t complex_t;

    const int coarse_nvol = m_block_index.coarse_nvol();
    const int num_vectors = m_testvectors.size();

    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);

    AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);

    complex_t *array1 = &m_coarse_array[0];

    int ith, nth, is_coarse, ns_coarse;
    set_threadtask(ith, nth, is_coarse, ns_coarse, coarse_nvol);

#pragma omp barrier

    for (int ivec = 0; ivec < num_vectors; ++ivec) {
        for (int block = is_coarse; block < ns_coarse; ++block) {
            real_t re1 = real(array1[block + coarse_nvol * (2 * ivec)]);
            real_t im1 = imag(array1[block + coarse_nvol * (2 * ivec)]);
            int index_re1 = index_c.idx_SPr(ivec, 0, block, 0);
            int index_im1 = index_c.idx_SPi(ivec, 0, block, 0);
            coarse_vector.set(index_re1, re1);
            coarse_vector.set(index_im1, im1);

            real_t re2 = real(array1[block + coarse_nvol * (2 * ivec + 1)]);
            real_t im2 = imag(array1[block + coarse_nvol * (2 * ivec + 1)]);
            int index_re2 = index_c.idx_SPr(ivec, 1, block, 0);
            int index_im2 = index_c.idx_SPi(ivec, 1, block, 0);
            coarse_vector.set(index_re2, re2);
            coarse_vector.set(index_im2, im2);
        }
    }
#pragma omp barrier
    coarse_vector.scal(real_t(0.5));
#pragma omp barrier
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::make_fine_vector(AFIELD2 &fine_vector,
                                                          const AFIELD1 &coarse_vector) const {
    vout.detailed("%s: make_fine_vector is called\n", class_name.c_str());

    typedef typename AFIELD1::real_t real_t;
    const int num_vectors = m_testvectors.size();
    assert(coarse_vector.nin() == 4 * num_vectors);

    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);
    const int coarse_nvol = m_block_index.coarse_nvol();

    const int Nxf = m_block_index.fine_lattice_size(0);
    const int Nyf = m_block_index.fine_lattice_size(1);
    const int Nzf = m_block_index.fine_lattice_size(2);
    const int Ntf = m_block_index.fine_lattice_size(3);
    const int Bx = Nxf / Nxc, By = Nyf / Nyc, Bz = Nzf / Nzc, Bt = Ntf / Ntc;
    const int vlenx = (sizeof(real_t) == 4) ? VLENXS : VLENXD;
    const int vleny = (sizeof(real_t) == 4) ? VLENYS : VLENYD;
    const int vlen = vlenx * vleny;

#ifdef __AVX512F__
    if (sizeof(real_t) == 4 && m_tv_fp16_valid && m_tv_fp16_nvec == num_vectors &&
        (Bx % vlenx == 0) && (By % vleny == 0) && fine_vector.nin() == 24) {
        const int Nxv = Nxf / vlenx, Nyv = Nyf / vleny;
        const int Bxv = Bx / vlenx, Byv = By / vleny;
        const int nhalf = m_tv_fp16_nhalf;
        const size_t per_vec = static_cast<size_t>(nhalf) * 4;
        AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);
        float *fp = reinterpret_cast<float *>(fine_vector.ptr(0));

        int ith, nth, ib_s, ib_e;
        set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);
        alignas(64) std::vector<float> asr(nhalf), asi(nhalf), adr(nhalf), adi(nhalf);

        for (int ib = ib_s; ib < ib_e; ++ib) {
            std::memset(asr.data(), 0, static_cast<size_t>(nhalf) * sizeof(float));
            std::memset(asi.data(), 0, static_cast<size_t>(nhalf) * sizeof(float));
            std::memset(adr.data(), 0, static_cast<size_t>(nhalf) * sizeof(float));
            std::memset(adi.data(), 0, static_cast<size_t>(nhalf) * sizeof(float));

            const uint16_t *blk_base = m_tv_fp16 + static_cast<size_t>(ib) * num_vectors * per_vec;
            for (int ivec = 0; ivec < num_vectors; ++ivec) {
                const __m512 cmr = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vector.cmp(index_c.idx_SPr(ivec, 0, ib, 0))));
                const __m512 cmi = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vector.cmp(index_c.idx_SPi(ivec, 0, ib, 0))));
                const __m512 cpr = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vector.cmp(index_c.idx_SPr(ivec, 1, ib, 0))));
                const __m512 cpi = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vector.cmp(index_c.idx_SPi(ivec, 1, ib, 0))));
                const uint16_t *v_sr = blk_base + static_cast<size_t>(ivec) * per_vec;
                const uint16_t *v_si = v_sr + nhalf;
                const uint16_t *v_dr = v_sr + 2 * nhalf;
                const uint16_t *v_di = v_sr + 3 * nhalf;
                for (int k = 0; k < nhalf; k += 16) {
                    const __m512 sr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + k)));
                    const __m512 si = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_si + k)));
                    const __m512 dr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_dr + k)));
                    const __m512 di = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_di + k)));

                    __m512 ar = _mm512_loadu_ps(asr.data() + k);
                    __m512 ai = _mm512_loadu_ps(asi.data() + k);
                    ar = _mm512_fmadd_ps(cmr, sr, ar);
                    ar = _mm512_fnmadd_ps(cmi, si, ar);
                    ai = _mm512_fmadd_ps(cmr, si, ai);
                    ai = _mm512_fmadd_ps(cmi, sr, ai);
                    _mm512_storeu_ps(asr.data() + k, ar);
                    _mm512_storeu_ps(asi.data() + k, ai);

                    __m512 br = _mm512_loadu_ps(adr.data() + k);
                    __m512 bi = _mm512_loadu_ps(adi.data() + k);
                    br = _mm512_fmadd_ps(cpr, dr, br);
                    br = _mm512_fnmadd_ps(cpi, di, br);
                    bi = _mm512_fmadd_ps(cpr, di, bi);
                    bi = _mm512_fmadd_ps(cpi, dr, bi);
                    _mm512_storeu_ps(adr.data() + k, br);
                    _mm512_storeu_ps(adi.data() + k, bi);
                }
            }

            const int bx = ib % Nxc;
            const int byzt = ib / Nxc;
            const int by = byzt % Nyc;
            const int bzt = byzt / Nyc;
            const int bz = bzt % Nzc;
            const int bt = bzt / Nzc;
            const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;
            int p_idx = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = it0 + kt;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = iz0 + kz;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = iy0 + ky;
                        const size_t sbase = static_cast<size_t>(ix0) +
                                             static_cast<size_t>(Nxv) *
                                                 (iy + static_cast<size_t>(Nyv) *
                                                           (iz + static_cast<size_t>(Nzf) * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            float *fs = fp + (sbase + kx) * (24 * VLENS);
                            for (int ic = 0; ic < 3; ++ic) {
                                for (int id = 0; id < 2; ++id) {
                                    const int o0r = (8 * ic + 2 * id) * VLENS;
                                    const int o0i = o0r + VLENS;
                                    const int o2r = (8 * ic + 2 * (id + 2)) * VLENS;
                                    const int o2i = o2r + VLENS;
                                    for (int k = 0; k < VLENS; ++k, ++p_idx) {
                                        fs[o0r + k] = asr[p_idx] + adr[p_idx];
                                        fs[o0i + k] = asi[p_idx] + adi[p_idx];
                                        fs[o2r + k] = asr[p_idx] - adr[p_idx];
                                        fs[o2i + k] = asi[p_idx] - adi[p_idx];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
#pragma omp barrier
        return;
    }
#endif
    if ((Bx % vlenx == 0) && (By % vleny == 0) && fine_vector.nin() == 24) {
        // 块并行融合延拓：单次遍历 testvectors，L1 缓存累加，零临时场与内层屏障
        // fine[id]   = sum_i [ a_i * v_i[id] + b_i * v_i[id+2] ]
        // fine[id+2] = sum_i [ b_i * v_i[id] + a_i * v_i[id+2] ]
        // 其中 a_i = 0.5*(c_m + c_p), b_i = 0.5*(c_m - c_p) (gm5[id2] = -v[id])
        const int Nxv = Nxf / vlenx, Nyv = Nyf / vleny;
        const int Bxv = Bx / vlenx, Byv = By / vleny;
        const int Bsites_v = Bxv * Byv * Bz * Bt;

        AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);
        real_t *fp = fine_vector.ptr(0);

        int ith, nth, ib_s, ib_e;
        set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);

        std::vector<real_t> acc(static_cast<size_t>(Bsites_v) * 24 * vlen);

        for (int ib = ib_s; ib < ib_e; ++ib) {
            const int bx = ib % Nxc;
            const int byzt = ib / Nxc;
            const int by = byzt % Nyc;
            const int bzt = byzt / Nyc;
            const int bz = bzt % Nzc;
            const int bt = bzt / Nzc;

            const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;
            std::fill(acc.begin(), acc.end(), real_t(0.0));

            for (int ivec = 0; ivec < num_vectors; ++ivec) {
                const real_t cm_r = coarse_vector.cmp(index_c.idx_SPr(ivec, 0, ib, 0));
                const real_t cm_i = coarse_vector.cmp(index_c.idx_SPi(ivec, 0, ib, 0));
                const real_t cp_r = coarse_vector.cmp(index_c.idx_SPr(ivec, 1, ib, 0));
                const real_t cp_i = coarse_vector.cmp(index_c.idx_SPi(ivec, 1, ib, 0));

                const real_t ar = real_t(0.5) * (cm_r + cp_r);
                const real_t ai = real_t(0.5) * (cm_i + cp_i);
                const real_t br = real_t(0.5) * (cm_r - cp_r);
                const real_t bi = real_t(0.5) * (cm_i - cp_i);

                const real_t *vp = const_cast<AFIELD2 &>(m_testvectors[ivec]).ptr(0);
                int ls = 0;
                for (int kt = 0; kt < Bt; ++kt) {
                    const int it = it0 + kt;
                    for (int kz = 0; kz < Bz; ++kz) {
                        const int iz = iz0 + kz;
                        for (int ky = 0; ky < Byv; ++ky) {
                            const int iy = iy0 + ky;
                            const size_t sbase = static_cast<size_t>(ix0) +
                                                 static_cast<size_t>(Nxv) *
                                                     (iy + static_cast<size_t>(Nyv) *
                                                               (iz + static_cast<size_t>(Nzf) * it));
                            for (int kx = 0; kx < Bxv; ++kx, ++ls) {
                                const real_t *vs = vp + (sbase + kx) * (24 * vlen);
                                real_t *as = acc.data() + static_cast<size_t>(ls) * (24 * vlen);
                                for (int ic = 0; ic < 3; ++ic) {
                                    for (int id = 0; id < 2; ++id) {
                                        const int o0r = (8 * ic + 2 * id) * vlen;
                                        const int o0i = o0r + vlen;
                                        const int o2r = (8 * ic + 2 * (id + 2)) * vlen;
                                        const int o2i = o2r + vlen;
                                        for (int k = 0; k < vlen; ++k) {
                                            const real_t v0r = vs[o0r + k], v0i = vs[o0i + k];
                                            const real_t v2r = vs[o2r + k], v2i = vs[o2i + k];
                                            as[o0r + k] += (ar * v0r - ai * v0i) + (br * v2r - bi * v2i);
                                            as[o0i + k] += (ar * v0i + ai * v0r) + (br * v2i + bi * v2r);
                                            as[o2r + k] += (br * v0r - bi * v0i) + (ar * v2r - ai * v2i);
                                            as[o2i + k] += (br * v0i + bi * v0r) + (ar * v2i + ai * v2r);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // 一次性写回 fine_vector
            int ls = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = it0 + kt;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = iz0 + kz;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = iy0 + ky;
                        const size_t sbase = static_cast<size_t>(ix0) +
                                             static_cast<size_t>(Nxv) *
                                                 (iy + static_cast<size_t>(Nyv) *
                                                           (iz + static_cast<size_t>(Nzf) * it));
                        for (int kx = 0; kx < Bxv; ++kx, ++ls) {
                            std::memcpy(fp + (sbase + kx) * (24 * vlen),
                                        acc.data() + static_cast<size_t>(ls) * (24 * vlen),
                                        static_cast<size_t>(24 * vlen) * sizeof(real_t));
                        }
                    }
                }
            }
        }
#pragma omp barrier
        return;
    }

    typedef typename AFIELD1::complex_t complex_t;
    set_coarse_array(coarse_vector);
#pragma omp barrier
    fine_vector.set(0.0);
    for (int ivec = 0; ivec < num_vectors; ++ivec) {
        m_afopr_fine->mult_gm5(m_tmp1, m_testvectors[ivec]);
#pragma omp barrier
        complex_t *array1 = &m_coarse_array[coarse_nvol * (2 * ivec)];
        block_axpy(fine_vector, array1, m_testvectors[ivec], real_t(0.5), m_block_index);
        complex_t *array2 = &m_coarse_array[coarse_nvol * (2 * ivec + 1)];
        block_axpy(fine_vector, array2, m_tmp1, real_t(0.5), m_block_index);
    }
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::make_coarse_vector(AFIELD1 &coarse_vector,
                                                            const AFIELD2 &fine_vector) const {
    vout.detailed("%s: make_coarse_vector is called\n", class_name.c_str());

    typedef typename AFIELD1::real_t real_t;
    const int num_vectors = m_testvectors.size();
    assert(coarse_vector.nin() == 4 * num_vectors);

    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);
    const int coarse_nvol = m_block_index.coarse_nvol();

    const int Nxf = m_block_index.fine_lattice_size(0);
    const int Nyf = m_block_index.fine_lattice_size(1);
    const int Nzf = m_block_index.fine_lattice_size(2);
    const int Ntf = m_block_index.fine_lattice_size(3);
    const int Bx = Nxf / Nxc, By = Nyf / Nyc, Bz = Nzf / Nzc, Bt = Ntf / Ntc;
    const int vlenx = (sizeof(real_t) == 4) ? VLENXS : VLENXD;
    const int vleny = (sizeof(real_t) == 4) ? VLENYS : VLENYD;
    const int vlen = vlenx * vleny;

#ifdef __AVX512F__
    if (sizeof(real_t) == 4 && m_tv_fp16_valid && m_tv_fp16_nvec == num_vectors &&
        (Bx % vlenx == 0) && (By % vleny == 0) && fine_vector.nin() == 24) {
        const int Nxv = Nxf / vlenx, Nyv = Nyf / vleny;
        const int Bxv = Bx / vlenx, Byv = By / vleny;
        const int nhalf = m_tv_fp16_nhalf;
        const size_t per_vec = static_cast<size_t>(nhalf) * 4;
        AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);
        const float *fp = reinterpret_cast<const float *>(const_cast<AFIELD2 &>(fine_vector).ptr(0));

        int ith, nth, ib_s, ib_e;
        set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);
        std::vector<float> fsr(nhalf), fsi(nhalf), fdr(nhalf), fdi(nhalf);

        for (int ib = ib_s; ib < ib_e; ++ib) {
            const int bx = ib % Nxc;
            const int byzt = ib / Nxc;
            const int by = byzt % Nyc;
            const int bzt = byzt / Nyc;
            const int bz = bzt % Nzc;
            const int bt = bzt / Nzc;
            const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;

            int p_idx = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = it0 + kt;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = iz0 + kz;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = iy0 + ky;
                        const size_t sbase = static_cast<size_t>(ix0) +
                                             static_cast<size_t>(Nxv) *
                                                 (iy + static_cast<size_t>(Nyv) *
                                                           (iz + static_cast<size_t>(Nzf) * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            const float *fs = fp + (sbase + kx) * (24 * VLENS);
                            for (int ic = 0; ic < 3; ++ic) {
                                for (int id = 0; id < 2; ++id) {
                                    const int o0r = (8 * ic + 2 * id) * VLENS;
                                    const int o0i = o0r + VLENS;
                                    const int o2r = (8 * ic + 2 * (id + 2)) * VLENS;
                                    const int o2i = o2r + VLENS;
                                    for (int k = 0; k < VLENS; ++k, ++p_idx) {
                                        fsr[p_idx] = fs[o0r + k] + fs[o2r + k];
                                        fsi[p_idx] = fs[o0i + k] + fs[o2i + k];
                                        fdr[p_idx] = fs[o0r + k] - fs[o2r + k];
                                        fdi[p_idx] = fs[o0i + k] - fs[o2i + k];
                                    }
                                }
                            }
                        }
                    }
                }
            }

            const uint16_t *blk_base = m_tv_fp16 + static_cast<size_t>(ib) * num_vectors * per_vec;
            for (int ivec = 0; ivec < num_vectors; ++ivec) {
                __m512 amr = _mm512_setzero_ps(), ami = _mm512_setzero_ps();
                __m512 apr = _mm512_setzero_ps(), api = _mm512_setzero_ps();
                const uint16_t *v_sr = blk_base + static_cast<size_t>(ivec) * per_vec;
                const uint16_t *v_si = v_sr + nhalf;
                const uint16_t *v_dr = v_sr + 2 * nhalf;
                const uint16_t *v_di = v_sr + 3 * nhalf;
                for (int k = 0; k < nhalf; k += 16) {
                    const __m512 vsr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + k)));
                    const __m512 vsi = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_si + k)));
                    const __m512 vdr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_dr + k)));
                    const __m512 vdi = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_di + k)));
                    const __m512 fr = _mm512_loadu_ps(fsr.data() + k);
                    const __m512 fi = _mm512_loadu_ps(fsi.data() + k);
                    const __m512 gr = _mm512_loadu_ps(fdr.data() + k);
                    const __m512 gi = _mm512_loadu_ps(fdi.data() + k);
                    amr = _mm512_fmadd_ps(vsr, fr, amr);
                    amr = _mm512_fmadd_ps(vsi, fi, amr);
                    ami = _mm512_fmadd_ps(vsr, fi, ami);
                    ami = _mm512_fnmadd_ps(vsi, fr, ami);
                    apr = _mm512_fmadd_ps(vdr, gr, apr);
                    apr = _mm512_fmadd_ps(vdi, gi, apr);
                    api = _mm512_fmadd_ps(vdr, gi, api);
                    api = _mm512_fnmadd_ps(vdi, gr, api);
                }
                coarse_vector.set(index_c.idx_SPr(ivec, 0, ib, 0), static_cast<real_t>(0.5f * _mm512_reduce_add_ps(amr)));
                coarse_vector.set(index_c.idx_SPi(ivec, 0, ib, 0), static_cast<real_t>(0.5f * _mm512_reduce_add_ps(ami)));
                coarse_vector.set(index_c.idx_SPr(ivec, 1, ib, 0), static_cast<real_t>(0.5f * _mm512_reduce_add_ps(apr)));
                coarse_vector.set(index_c.idx_SPi(ivec, 1, ib, 0), static_cast<real_t>(0.5f * _mm512_reduce_add_ps(api)));
            }
        }
#pragma omp barrier
        return;
    }
#endif
    if ((Bx % vlenx == 0) && (By % vleny == 0) && fine_vector.nin() == 24) {
        // 块并行融合限制：利用 (1 ± gm5) 厄米对称性，在 L1 缓存中预计算
        // f_sum = f[id] + f[id+2] (ch=-1) 与 f_diff = f[id] - f[id+2] (ch=+1)，
        // 单次遍历 testvectors 直接同时完成两种手征内积，零临时场与内层屏障。
        const int Nxv = Nxf / vlenx, Nyv = Nyf / vleny;
        const int Bxv = Bx / vlenx, Byv = By / vleny;
        const int Bsites_v = Bxv * Byv * Bz * Bt;

        AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);
        const real_t *fp = const_cast<AFIELD2 &>(fine_vector).ptr(0);

        int ith, nth, ib_s, ib_e;
        set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);

        std::vector<real_t> fsum(static_cast<size_t>(Bsites_v) * 12 * vlen);
        std::vector<real_t> fdiff(static_cast<size_t>(Bsites_v) * 12 * vlen);

        for (int ib = ib_s; ib < ib_e; ++ib) {
            const int bx = ib % Nxc;
            const int byzt = ib / Nxc;
            const int by = byzt % Nyc;
            const int bzt = byzt / Nyc;
            const int bz = bzt % Nzc;
            const int bt = bzt / Nzc;

            const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;

            // 预计算本块 f_sum 和 f_diff（总计 24 KB 驻留 L1）
            int ls = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = it0 + kt;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = iz0 + kz;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = iy0 + ky;
                        const size_t sbase = static_cast<size_t>(ix0) +
                                             static_cast<size_t>(Nxv) *
                                                 (iy + static_cast<size_t>(Nyv) *
                                                           (iz + static_cast<size_t>(Nzf) * it));
                        for (int kx = 0; kx < Bxv; ++kx, ++ls) {
                            const real_t *fs = fp + (sbase + kx) * (24 * vlen);
                            real_t *sp = fsum.data() + static_cast<size_t>(ls) * (12 * vlen);
                            real_t *dp = fdiff.data() + static_cast<size_t>(ls) * (12 * vlen);
                            for (int ic = 0; ic < 3; ++ic) {
                                for (int id = 0; id < 2; ++id) {
                                    const int o0r = (8 * ic + 2 * id) * vlen;
                                    const int o0i = o0r + vlen;
                                    const int o2r = (8 * ic + 2 * (id + 2)) * vlen;
                                    const int o2i = o2r + vlen;
                                    const int hr = (4 * ic + 2 * id) * vlen;
                                    const int hi = hr + vlen;
                                    for (int k = 0; k < vlen; ++k) {
                                        sp[hr + k] = fs[o0r + k] + fs[o2r + k];
                                        sp[hi + k] = fs[o0i + k] + fs[o2i + k];
                                        dp[hr + k] = fs[o0r + k] - fs[o2r + k];
                                        dp[hi + k] = fs[o0i + k] - fs[o2i + k];
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // 单次扫描全部测试向量并写入 coarse_vector
            for (int ivec = 0; ivec < num_vectors; ++ivec) {
                const real_t *vp = const_cast<AFIELD2 &>(m_testvectors[ivec]).ptr(0);
                real_t mr = 0.0, mi = 0.0, pr = 0.0, pi = 0.0;
                int ls2 = 0;
                for (int kt = 0; kt < Bt; ++kt) {
                    const int it = it0 + kt;
                    for (int kz = 0; kz < Bz; ++kz) {
                        const int iz = iz0 + kz;
                        for (int ky = 0; ky < Byv; ++ky) {
                            const int iy = iy0 + ky;
                            const size_t sbase = static_cast<size_t>(ix0) +
                                                 static_cast<size_t>(Nxv) *
                                                     (iy + static_cast<size_t>(Nyv) *
                                                               (iz + static_cast<size_t>(Nzf) * it));
                            for (int kx = 0; kx < Bxv; ++kx, ++ls2) {
                                const real_t *vs = vp + (sbase + kx) * (24 * vlen);
                                const real_t *sp = fsum.data() + static_cast<size_t>(ls2) * (12 * vlen);
                                const real_t *dp = fdiff.data() + static_cast<size_t>(ls2) * (12 * vlen);
                                for (int ic = 0; ic < 3; ++ic) {
                                    for (int id = 0; id < 2; ++id) {
                                        const int o0r = (8 * ic + 2 * id) * vlen;
                                        const int o0i = o0r + vlen;
                                        const int o2r = (8 * ic + 2 * (id + 2)) * vlen;
                                        const int o2i = o2r + vlen;
                                        const int hr = (4 * ic + 2 * id) * vlen;
                                        const int hi = hr + vlen;
                                        for (int k = 0; k < vlen; ++k) {
                                            const real_t vsr = vs[o0r + k] + vs[o2r + k];
                                            const real_t vsi = vs[o0i + k] + vs[o2i + k];
                                            const real_t vdr = vs[o0r + k] - vs[o2r + k];
                                            const real_t vdi = vs[o0i + k] - vs[o2i + k];
                                            const real_t fsr = sp[hr + k], fsi = sp[hi + k];
                                            const real_t fdr = dp[hr + k], fdi = dp[hi + k];
                                            mr += vsr * fsr + vsi * fsi;
                                            mi += vsr * fsi - vsi * fsr;
                                            pr += vdr * fdr + vdi * fdi;
                                            pi += vdr * fdi - vdi * fdr;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                coarse_vector.set(index_c.idx_SPr(ivec, 0, ib, 0), static_cast<real_t>(0.5 * mr));
                coarse_vector.set(index_c.idx_SPi(ivec, 0, ib, 0), static_cast<real_t>(0.5 * mi));
                coarse_vector.set(index_c.idx_SPr(ivec, 1, ib, 0), static_cast<real_t>(0.5 * pr));
                coarse_vector.set(index_c.idx_SPi(ivec, 1, ib, 0), static_cast<real_t>(0.5 * pi));
            }
        }
#pragma omp barrier
        return;
    }

    typedef typename AFIELD1::complex_t complex_t;
    for (int ivec = 0; ivec < num_vectors; ++ivec) {
        copy(m_tmp1, m_testvectors[ivec]);
        m_afopr_fine->mult_gm5(m_tmp2, m_testvectors[ivec]);
#pragma omp barrier
        axpy(m_tmp1, -1.0, m_tmp2);
        axpy(m_tmp2, +1.0, m_testvectors[ivec]);
#pragma omp barrier
        complex_t *array1 = &m_coarse_array[coarse_nvol * (2 * ivec)];
        block_dotc(array1, m_tmp1, fine_vector, m_block_index);
        complex_t *array2 = &m_coarse_array[coarse_nvol * (2 * ivec + 1)];
        block_dotc(array2, m_tmp2, fine_vector, m_block_index);
#pragma omp barrier
    }
    set_coarse_vector(coarse_vector);
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::make_fine_vector_batch(
    AFIELD2 *const *fine_vectors, const AFIELD1 *const *coarse_vectors, int nrhs) const {
#ifdef __AVX512F__
    typedef typename AFIELD1::real_t real_t;
    const int num_vectors = static_cast<int>(m_testvectors.size());
    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);
    const int coarse_nvol = m_block_index.coarse_nvol();
    const int Nxf = m_block_index.fine_lattice_size(0);
    const int Nyf = m_block_index.fine_lattice_size(1);
    const int Nzf = m_block_index.fine_lattice_size(2);
    const int Ntf = m_block_index.fine_lattice_size(3);
    const int Bx = Nxf / Nxc, By = Nyf / Nyc, Bz = Nzf / Nzc, Bt = Ntf / Ntc;
    if (sizeof(real_t) == 4 && m_tv_fp16_valid && m_tv_fp16_nvec == num_vectors &&
        nrhs >= 2 && nrhs <= 4 && (Bx % VLENXS == 0) && (By % VLENYS == 0) && m_nin == 24) {
        const int Nxv = Nxf / VLENXS, Nyv = Nyf / VLENYS;
        const int Bxv = Bx / VLENXS, Byv = By / VLENYS;
        const int nhalf = m_tv_fp16_nhalf;
        const size_t per_vec = static_cast<size_t>(nhalf) * 4;
        AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);

        float *fps[4];
        for (int r = 0; r < nrhs; ++r)
            fps[r] = reinterpret_cast<float *>(fine_vectors[r]->ptr(0));

        int ith, nth, ib_s, ib_e;
        set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);
        std::vector<float> asr(nrhs * nhalf), asi(nrhs * nhalf), adr(nrhs * nhalf), adi(nrhs * nhalf);

        for (int ib = ib_s; ib < ib_e; ++ib) {
            std::memset(asr.data(), 0, asr.size() * sizeof(float));
            std::memset(asi.data(), 0, asi.size() * sizeof(float));
            std::memset(adr.data(), 0, adr.size() * sizeof(float));
            std::memset(adi.data(), 0, adi.size() * sizeof(float));

            const uint16_t *blk_base = m_tv_fp16 + static_cast<size_t>(ib) * num_vectors * per_vec;
            if (nrhs == 4) {
                float cmr_s[4][64], cmi_s[4][64], cpr_s[4][64], cpi_s[4][64];
                for (int ivec = 0; ivec < num_vectors; ++ivec) {
                    const int idx_mr = index_c.idx_SPr(ivec, 0, ib, 0);
                    const int idx_mi = index_c.idx_SPi(ivec, 0, ib, 0);
                    const int idx_pr = index_c.idx_SPr(ivec, 1, ib, 0);
                    const int idx_pi = index_c.idx_SPi(ivec, 1, ib, 0);
                    for (int r = 0; r < 4; ++r) {
                        cmr_s[r][ivec] = 0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_mr));
                        cmi_s[r][ivec] = 0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_mi));
                        cpr_s[r][ivec] = 0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_pr));
                        cpi_s[r][ivec] = 0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_pi));
                    }
                }
                for (int k = 0; k < nhalf; k += 16) {
                    __m512 ar0 = _mm512_setzero_ps(), ai0 = _mm512_setzero_ps();
                    __m512 ar1 = _mm512_setzero_ps(), ai1 = _mm512_setzero_ps();
                    __m512 ar2 = _mm512_setzero_ps(), ai2 = _mm512_setzero_ps();
                    __m512 ar3 = _mm512_setzero_ps(), ai3 = _mm512_setzero_ps();
                    __m512 br0 = _mm512_setzero_ps(), bi0 = _mm512_setzero_ps();
                    __m512 br1 = _mm512_setzero_ps(), bi1 = _mm512_setzero_ps();
                    __m512 br2 = _mm512_setzero_ps(), bi2 = _mm512_setzero_ps();
                    __m512 br3 = _mm512_setzero_ps(), bi3 = _mm512_setzero_ps();
                    for (int ivec = 0; ivec < num_vectors; ++ivec) {
                        const uint16_t *v_sr = blk_base + static_cast<size_t>(ivec) * per_vec + k;
                        const __m512 sr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr)));
                        const __m512 si = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + nhalf)));
                        const __m512 dr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + 2 * nhalf)));
                        const __m512 di = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + 3 * nhalf)));
                        __m512 cr, ci;
                        cr = _mm512_set1_ps(cmr_s[0][ivec]); ci = _mm512_set1_ps(cmi_s[0][ivec]);
                        ar0 = _mm512_fmadd_ps(cr, sr, ar0); ar0 = _mm512_fnmadd_ps(ci, si, ar0);
                        ai0 = _mm512_fmadd_ps(cr, si, ai0); ai0 = _mm512_fmadd_ps(ci, sr, ai0);
                        cr = _mm512_set1_ps(cmr_s[1][ivec]); ci = _mm512_set1_ps(cmi_s[1][ivec]);
                        ar1 = _mm512_fmadd_ps(cr, sr, ar1); ar1 = _mm512_fnmadd_ps(ci, si, ar1);
                        ai1 = _mm512_fmadd_ps(cr, si, ai1); ai1 = _mm512_fmadd_ps(ci, sr, ai1);
                        cr = _mm512_set1_ps(cmr_s[2][ivec]); ci = _mm512_set1_ps(cmi_s[2][ivec]);
                        ar2 = _mm512_fmadd_ps(cr, sr, ar2); ar2 = _mm512_fnmadd_ps(ci, si, ar2);
                        ai2 = _mm512_fmadd_ps(cr, si, ai2); ai2 = _mm512_fmadd_ps(ci, sr, ai2);
                        cr = _mm512_set1_ps(cmr_s[3][ivec]); ci = _mm512_set1_ps(cmi_s[3][ivec]);
                        ar3 = _mm512_fmadd_ps(cr, sr, ar3); ar3 = _mm512_fnmadd_ps(ci, si, ar3);
                        ai3 = _mm512_fmadd_ps(cr, si, ai3); ai3 = _mm512_fmadd_ps(ci, sr, ai3);

                        cr = _mm512_set1_ps(cpr_s[0][ivec]); ci = _mm512_set1_ps(cpi_s[0][ivec]);
                        br0 = _mm512_fmadd_ps(cr, dr, br0); br0 = _mm512_fnmadd_ps(ci, di, br0);
                        bi0 = _mm512_fmadd_ps(cr, di, bi0); bi0 = _mm512_fmadd_ps(ci, dr, bi0);
                        cr = _mm512_set1_ps(cpr_s[1][ivec]); ci = _mm512_set1_ps(cpi_s[1][ivec]);
                        br1 = _mm512_fmadd_ps(cr, dr, br1); br1 = _mm512_fnmadd_ps(ci, di, br1);
                        bi1 = _mm512_fmadd_ps(cr, di, bi1); bi1 = _mm512_fmadd_ps(ci, dr, bi1);
                        cr = _mm512_set1_ps(cpr_s[2][ivec]); ci = _mm512_set1_ps(cpi_s[2][ivec]);
                        br2 = _mm512_fmadd_ps(cr, dr, br2); br2 = _mm512_fnmadd_ps(ci, di, br2);
                        bi2 = _mm512_fmadd_ps(cr, di, bi2); bi2 = _mm512_fmadd_ps(ci, dr, bi2);
                        cr = _mm512_set1_ps(cpr_s[3][ivec]); ci = _mm512_set1_ps(cpi_s[3][ivec]);
                        br3 = _mm512_fmadd_ps(cr, dr, br3); br3 = _mm512_fnmadd_ps(ci, di, br3);
                        bi3 = _mm512_fmadd_ps(cr, di, bi3); bi3 = _mm512_fmadd_ps(ci, dr, bi3);
                    }
                    _mm512_storeu_ps(asr.data() + 0 * nhalf + k, ar0); _mm512_storeu_ps(asi.data() + 0 * nhalf + k, ai0);
                    _mm512_storeu_ps(asr.data() + 1 * nhalf + k, ar1); _mm512_storeu_ps(asi.data() + 1 * nhalf + k, ai1);
                    _mm512_storeu_ps(asr.data() + 2 * nhalf + k, ar2); _mm512_storeu_ps(asi.data() + 2 * nhalf + k, ai2);
                    _mm512_storeu_ps(asr.data() + 3 * nhalf + k, ar3); _mm512_storeu_ps(asi.data() + 3 * nhalf + k, ai3);
                    _mm512_storeu_ps(adr.data() + 0 * nhalf + k, br0); _mm512_storeu_ps(adi.data() + 0 * nhalf + k, bi0);
                    _mm512_storeu_ps(adr.data() + 1 * nhalf + k, br1); _mm512_storeu_ps(adi.data() + 1 * nhalf + k, bi1);
                    _mm512_storeu_ps(adr.data() + 2 * nhalf + k, br2); _mm512_storeu_ps(adi.data() + 2 * nhalf + k, bi2);
                    _mm512_storeu_ps(adr.data() + 3 * nhalf + k, br3); _mm512_storeu_ps(adi.data() + 3 * nhalf + k, bi3);
                }
            } else {
                for (int ivec = 0; ivec < num_vectors; ++ivec) {
                    __m512 cmr[4], cmi[4], cpr[4], cpi[4];
                    const int idx_mr = index_c.idx_SPr(ivec, 0, ib, 0);
                    const int idx_mi = index_c.idx_SPi(ivec, 0, ib, 0);
                    const int idx_pr = index_c.idx_SPr(ivec, 1, ib, 0);
                    const int idx_pi = index_c.idx_SPi(ivec, 1, ib, 0);
                    for (int r = 0; r < nrhs; ++r) {
                        cmr[r] = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_mr)));
                        cmi[r] = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_mi)));
                        cpr[r] = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_pr)));
                        cpi[r] = _mm512_set1_ps(0.5f * static_cast<float>(coarse_vectors[r]->cmp(idx_pi)));
                    }
                    const uint16_t *v_sr = blk_base + static_cast<size_t>(ivec) * per_vec;
                    const uint16_t *v_si = v_sr + nhalf;
                    const uint16_t *v_dr = v_sr + 2 * nhalf;
                    const uint16_t *v_di = v_sr + 3 * nhalf;
                    for (int k = 0; k < nhalf; k += 16) {
                        const __m512 sr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + k)));
                        const __m512 si = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_si + k)));
                        const __m512 dr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_dr + k)));
                        const __m512 di = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_di + k)));
                        for (int r = 0; r < nrhs; ++r) {
                            const size_t off = static_cast<size_t>(r) * nhalf + k;
                            __m512 ar = _mm512_loadu_ps(asr.data() + off);
                            __m512 ai = _mm512_loadu_ps(asi.data() + off);
                            ar = _mm512_fmadd_ps(cmr[r], sr, ar);
                            ar = _mm512_fnmadd_ps(cmi[r], si, ar);
                            ai = _mm512_fmadd_ps(cmr[r], si, ai);
                            ai = _mm512_fmadd_ps(cmi[r], sr, ai);
                            _mm512_storeu_ps(asr.data() + off, ar);
                            _mm512_storeu_ps(asi.data() + off, ai);

                            __m512 br = _mm512_loadu_ps(adr.data() + off);
                            __m512 bi = _mm512_loadu_ps(adi.data() + off);
                            br = _mm512_fmadd_ps(cpr[r], dr, br);
                            br = _mm512_fnmadd_ps(cpi[r], di, br);
                            bi = _mm512_fmadd_ps(cpr[r], di, bi);
                            bi = _mm512_fmadd_ps(cpi[r], dr, bi);
                            _mm512_storeu_ps(adr.data() + off, br);
                            _mm512_storeu_ps(adi.data() + off, bi);
                        }
                    }
                }
            }

            const int bx = ib % Nxc;
            const int byzt = ib / Nxc;
            const int by = byzt % Nyc;
            const int bzt = byzt / Nyc;
            const int bz = bzt % Nzc;
            const int bt = bzt / Nzc;
            const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;
            for (int r = 0; r < nrhs; ++r) {
                const float *rsr = asr.data() + static_cast<size_t>(r) * nhalf;
                const float *rsi = asi.data() + static_cast<size_t>(r) * nhalf;
                const float *rdr = adr.data() + static_cast<size_t>(r) * nhalf;
                const float *rdi = adi.data() + static_cast<size_t>(r) * nhalf;
                float *fp = fps[r];
                int p_idx = 0;
                for (int kt = 0; kt < Bt; ++kt) {
                    const int it = it0 + kt;
                    for (int kz = 0; kz < Bz; ++kz) {
                        const int iz = iz0 + kz;
                        for (int ky = 0; ky < Byv; ++ky) {
                            const int iy = iy0 + ky;
                            const size_t sbase = static_cast<size_t>(ix0) +
                                                 static_cast<size_t>(Nxv) *
                                                     (iy + static_cast<size_t>(Nyv) *
                                                               (iz + static_cast<size_t>(Nzf) * it));
                            for (int kx = 0; kx < Bxv; ++kx) {
                                float *fs = fp + (sbase + kx) * (24 * VLENS);
                                for (int ic = 0; ic < 3; ++ic) {
                                    for (int id = 0; id < 2; ++id) {
                                        const int o0r = (8 * ic + 2 * id) * VLENS;
                                        const int o0i = o0r + VLENS;
                                        const int o2r = (8 * ic + 2 * (id + 2)) * VLENS;
                                        const int o2i = o2r + VLENS;
                                        for (int k = 0; k < VLENS; ++k, ++p_idx) {
                                            fs[o0r + k] = rsr[p_idx] + rdr[p_idx];
                                            fs[o0i + k] = rsi[p_idx] + rdi[p_idx];
                                            fs[o2r + k] = rsr[p_idx] - rdr[p_idx];
                                            fs[o2i + k] = rsi[p_idx] - rdi[p_idx];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
#pragma omp barrier
        return;
    }
#endif
    for (int r = 0; r < nrhs; ++r)
        make_fine_vector(*fine_vectors[r], *coarse_vectors[r]);
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::make_coarse_vector_batch(
    AFIELD1 *const *coarse_vectors, const AFIELD2 *const *fine_vectors, int nrhs) const {
#ifdef __AVX512F__
    typedef typename AFIELD1::real_t real_t;
    const int num_vectors = static_cast<int>(m_testvectors.size());
    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);
    const int coarse_nvol = m_block_index.coarse_nvol();
    const int Nxf = m_block_index.fine_lattice_size(0);
    const int Nyf = m_block_index.fine_lattice_size(1);
    const int Nzf = m_block_index.fine_lattice_size(2);
    const int Ntf = m_block_index.fine_lattice_size(3);
    const int Bx = Nxf / Nxc, By = Nyf / Nyc, Bz = Nzf / Nzc, Bt = Ntf / Ntc;
    if (sizeof(real_t) == 4 && m_tv_fp16_valid && m_tv_fp16_nvec == num_vectors &&
        nrhs >= 2 && nrhs <= 4 && (Bx % VLENXS == 0) && (By % VLENYS == 0) && m_nin == 24) {
        const int Nxv = Nxf / VLENXS, Nyv = Nyf / VLENYS;
        const int Bxv = Bx / VLENXS, Byv = By / VLENYS;
        const int nhalf = m_tv_fp16_nhalf;
        const size_t per_vec = static_cast<size_t>(nhalf) * 4;
        AIndex_coarse_lex<real_t, AFIELD1::IMPL> index_c(Nxc, Nyc, Nzc, Ntc, num_vectors, 2);

        const float *fps[4];
        for (int r = 0; r < nrhs; ++r)
            fps[r] = reinterpret_cast<const float *>(const_cast<AFIELD2 *>(fine_vectors[r])->ptr(0));

        int ith, nth, ib_s, ib_e;
        set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);
        std::vector<float> fsr(nrhs * nhalf), fsi(nrhs * nhalf), fdr(nrhs * nhalf), fdi(nrhs * nhalf);

        for (int ib = ib_s; ib < ib_e; ++ib) {
            const int bx = ib % Nxc;
            const int byzt = ib / Nxc;
            const int by = byzt % Nyc;
            const int bzt = byzt / Nyc;
            const int bz = bzt % Nzc;
            const int bt = bzt / Nzc;
            const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;

            for (int r = 0; r < nrhs; ++r) {
                float *rsr = fsr.data() + static_cast<size_t>(r) * nhalf;
                float *rsi = fsi.data() + static_cast<size_t>(r) * nhalf;
                float *rdr = fdr.data() + static_cast<size_t>(r) * nhalf;
                float *rdi = fdi.data() + static_cast<size_t>(r) * nhalf;
                const float *fp = fps[r];
                int p_idx = 0;
                for (int kt = 0; kt < Bt; ++kt) {
                    const int it = it0 + kt;
                    for (int kz = 0; kz < Bz; ++kz) {
                        const int iz = iz0 + kz;
                        for (int ky = 0; ky < Byv; ++ky) {
                            const int iy = iy0 + ky;
                            const size_t sbase = static_cast<size_t>(ix0) +
                                                 static_cast<size_t>(Nxv) *
                                                     (iy + static_cast<size_t>(Nyv) *
                                                               (iz + static_cast<size_t>(Nzf) * it));
                            for (int kx = 0; kx < Bxv; ++kx) {
                                const float *fs = fp + (sbase + kx) * (24 * VLENS);
                                for (int ic = 0; ic < 3; ++ic) {
                                    for (int id = 0; id < 2; ++id) {
                                        const int o0r = (8 * ic + 2 * id) * VLENS;
                                        const int o0i = o0r + VLENS;
                                        const int o2r = (8 * ic + 2 * (id + 2)) * VLENS;
                                        const int o2i = o2r + VLENS;
                                        for (int k = 0; k < VLENS; ++k, ++p_idx) {
                                            rsr[p_idx] = fs[o0r + k] + fs[o2r + k];
                                            rsi[p_idx] = fs[o0i + k] + fs[o2i + k];
                                            rdr[p_idx] = fs[o0r + k] - fs[o2r + k];
                                            rdi[p_idx] = fs[o0i + k] - fs[o2i + k];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            const uint16_t *blk_base = m_tv_fp16 + static_cast<size_t>(ib) * num_vectors * per_vec;
            if (nrhs == 4) {
                const float *fsr0 = fsr.data(), *fsr1 = fsr0 + nhalf, *fsr2 = fsr1 + nhalf, *fsr3 = fsr2 + nhalf;
                const float *fsi0 = fsi.data(), *fsi1 = fsi0 + nhalf, *fsi2 = fsi1 + nhalf, *fsi3 = fsi2 + nhalf;
                const float *fdr0 = fdr.data(), *fdr1 = fdr0 + nhalf, *fdr2 = fdr1 + nhalf, *fdr3 = fdr2 + nhalf;
                const float *fdi0 = fdi.data(), *fdi1 = fdi0 + nhalf, *fdi2 = fdi1 + nhalf, *fdi3 = fdi2 + nhalf;
                for (int ivec = 0; ivec < num_vectors; ++ivec) {
                    __m512 amr0 = _mm512_setzero_ps(), ami0 = _mm512_setzero_ps();
                    __m512 amr1 = _mm512_setzero_ps(), ami1 = _mm512_setzero_ps();
                    __m512 amr2 = _mm512_setzero_ps(), ami2 = _mm512_setzero_ps();
                    __m512 amr3 = _mm512_setzero_ps(), ami3 = _mm512_setzero_ps();
                    __m512 apr0 = _mm512_setzero_ps(), api0 = _mm512_setzero_ps();
                    __m512 apr1 = _mm512_setzero_ps(), api1 = _mm512_setzero_ps();
                    __m512 apr2 = _mm512_setzero_ps(), api2 = _mm512_setzero_ps();
                    __m512 apr3 = _mm512_setzero_ps(), api3 = _mm512_setzero_ps();
                    const uint16_t *v_sr = blk_base + static_cast<size_t>(ivec) * per_vec;
                    const uint16_t *v_si = v_sr + nhalf;
                    const uint16_t *v_dr = v_sr + 2 * nhalf;
                    const uint16_t *v_di = v_sr + 3 * nhalf;
                    for (int k = 0; k < nhalf; k += 16) {
                        const __m512 vsr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + k)));
                        const __m512 vsi = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_si + k)));
                        const __m512 vdr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_dr + k)));
                        const __m512 vdi = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_di + k)));
                        __m512 fr, fi, gr, gi;
                        fr = _mm512_loadu_ps(fsr0 + k); fi = _mm512_loadu_ps(fsi0 + k);
                        amr0 = _mm512_fmadd_ps(vsr, fr, amr0); amr0 = _mm512_fmadd_ps(vsi, fi, amr0);
                        ami0 = _mm512_fmadd_ps(vsr, fi, ami0); ami0 = _mm512_fnmadd_ps(vsi, fr, ami0);
                        fr = _mm512_loadu_ps(fsr1 + k); fi = _mm512_loadu_ps(fsi1 + k);
                        amr1 = _mm512_fmadd_ps(vsr, fr, amr1); amr1 = _mm512_fmadd_ps(vsi, fi, amr1);
                        ami1 = _mm512_fmadd_ps(vsr, fi, ami1); ami1 = _mm512_fnmadd_ps(vsi, fr, ami1);
                        fr = _mm512_loadu_ps(fsr2 + k); fi = _mm512_loadu_ps(fsi2 + k);
                        amr2 = _mm512_fmadd_ps(vsr, fr, amr2); amr2 = _mm512_fmadd_ps(vsi, fi, amr2);
                        ami2 = _mm512_fmadd_ps(vsr, fi, ami2); ami2 = _mm512_fnmadd_ps(vsi, fr, ami2);
                        fr = _mm512_loadu_ps(fsr3 + k); fi = _mm512_loadu_ps(fsi3 + k);
                        amr3 = _mm512_fmadd_ps(vsr, fr, amr3); amr3 = _mm512_fmadd_ps(vsi, fi, amr3);
                        ami3 = _mm512_fmadd_ps(vsr, fi, ami3); ami3 = _mm512_fnmadd_ps(vsi, fr, ami3);

                        gr = _mm512_loadu_ps(fdr0 + k); gi = _mm512_loadu_ps(fdi0 + k);
                        apr0 = _mm512_fmadd_ps(vdr, gr, apr0); apr0 = _mm512_fmadd_ps(vdi, gi, apr0);
                        api0 = _mm512_fmadd_ps(vdr, gi, api0); api0 = _mm512_fnmadd_ps(vdi, gr, api0);
                        gr = _mm512_loadu_ps(fdr1 + k); gi = _mm512_loadu_ps(fdi1 + k);
                        apr1 = _mm512_fmadd_ps(vdr, gr, apr1); apr1 = _mm512_fmadd_ps(vdi, gi, apr1);
                        api1 = _mm512_fmadd_ps(vdr, gi, api1); api1 = _mm512_fnmadd_ps(vdi, gr, api1);
                        gr = _mm512_loadu_ps(fdr2 + k); gi = _mm512_loadu_ps(fdi2 + k);
                        apr2 = _mm512_fmadd_ps(vdr, gr, apr2); apr2 = _mm512_fmadd_ps(vdi, gi, apr2);
                        api2 = _mm512_fmadd_ps(vdr, gi, api2); api2 = _mm512_fnmadd_ps(vdi, gr, api2);
                        gr = _mm512_loadu_ps(fdr3 + k); gi = _mm512_loadu_ps(fdi3 + k);
                        apr3 = _mm512_fmadd_ps(vdr, gr, apr3); apr3 = _mm512_fmadd_ps(vdi, gi, apr3);
                        api3 = _mm512_fmadd_ps(vdr, gi, api3); api3 = _mm512_fnmadd_ps(vdi, gr, api3);
                    }
                    const int idx_mr = index_c.idx_SPr(ivec, 0, ib, 0);
                    const int idx_mi = index_c.idx_SPi(ivec, 0, ib, 0);
                    const int idx_pr = index_c.idx_SPr(ivec, 1, ib, 0);
                    const int idx_pi = index_c.idx_SPi(ivec, 1, ib, 0);
                    coarse_vectors[0]->set(idx_mr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(amr0)));
                    coarse_vectors[0]->set(idx_mi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(ami0)));
                    coarse_vectors[0]->set(idx_pr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(apr0)));
                    coarse_vectors[0]->set(idx_pi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(api0)));
                    coarse_vectors[1]->set(idx_mr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(amr1)));
                    coarse_vectors[1]->set(idx_mi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(ami1)));
                    coarse_vectors[1]->set(idx_pr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(apr1)));
                    coarse_vectors[1]->set(idx_pi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(api1)));
                    coarse_vectors[2]->set(idx_mr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(amr2)));
                    coarse_vectors[2]->set(idx_mi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(ami2)));
                    coarse_vectors[2]->set(idx_pr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(apr2)));
                    coarse_vectors[2]->set(idx_pi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(api2)));
                    coarse_vectors[3]->set(idx_mr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(amr3)));
                    coarse_vectors[3]->set(idx_mi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(ami3)));
                    coarse_vectors[3]->set(idx_pr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(apr3)));
                    coarse_vectors[3]->set(idx_pi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(api3)));
                }
            } else {
                for (int ivec = 0; ivec < num_vectors; ++ivec) {
                    __m512 amr[4], ami[4], apr[4], api[4];
                    for (int r = 0; r < nrhs; ++r) {
                        amr[r] = _mm512_setzero_ps(); ami[r] = _mm512_setzero_ps();
                        apr[r] = _mm512_setzero_ps(); api[r] = _mm512_setzero_ps();
                    }
                    const uint16_t *v_sr = blk_base + static_cast<size_t>(ivec) * per_vec;
                    const uint16_t *v_si = v_sr + nhalf;
                    const uint16_t *v_dr = v_sr + 2 * nhalf;
                    const uint16_t *v_di = v_sr + 3 * nhalf;
                    for (int k = 0; k < nhalf; k += 16) {
                        const __m512 vsr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_sr + k)));
                        const __m512 vsi = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_si + k)));
                        const __m512 vdr = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_dr + k)));
                        const __m512 vdi = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(v_di + k)));
                        for (int r = 0; r < nrhs; ++r) {
                            const size_t off = static_cast<size_t>(r) * nhalf + k;
                            const __m512 fr = _mm512_loadu_ps(fsr.data() + off);
                            const __m512 fi = _mm512_loadu_ps(fsi.data() + off);
                            const __m512 gr = _mm512_loadu_ps(fdr.data() + off);
                            const __m512 gi = _mm512_loadu_ps(fdi.data() + off);
                            amr[r] = _mm512_fmadd_ps(vsr, fr, amr[r]); amr[r] = _mm512_fmadd_ps(vsi, fi, amr[r]);
                            ami[r] = _mm512_fmadd_ps(vsr, fi, ami[r]); ami[r] = _mm512_fnmadd_ps(vsi, fr, ami[r]);
                            apr[r] = _mm512_fmadd_ps(vdr, gr, apr[r]); apr[r] = _mm512_fmadd_ps(vdi, gi, apr[r]);
                            api[r] = _mm512_fmadd_ps(vdr, gi, api[r]); api[r] = _mm512_fnmadd_ps(vdi, gr, api[r]);
                        }
                    }
                    const int idx_mr = index_c.idx_SPr(ivec, 0, ib, 0);
                    const int idx_mi = index_c.idx_SPi(ivec, 0, ib, 0);
                    const int idx_pr = index_c.idx_SPr(ivec, 1, ib, 0);
                    const int idx_pi = index_c.idx_SPi(ivec, 1, ib, 0);
                    for (int r = 0; r < nrhs; ++r) {
                        coarse_vectors[r]->set(idx_mr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(amr[r])));
                        coarse_vectors[r]->set(idx_mi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(ami[r])));
                        coarse_vectors[r]->set(idx_pr, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(apr[r])));
                        coarse_vectors[r]->set(idx_pi, static_cast<real_t>(0.5f * _mm512_reduce_add_ps(api[r])));
                    }
                }
            }
        }
#pragma omp barrier
        return;
    }
#endif
    for (int r = 0; r < nrhs; ++r)
        make_coarse_vector(*coarse_vectors[r], *fine_vectors[r]);
}

template <class AFIELD1, class AFIELD2> void MultiGrid_Clover<AFIELD1, AFIELD2>::gramschmidt() {
    gramschmidt(m_testvectors);
    pack_testvectors_fp16();
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::pack_testvectors_fp16() const {
#ifdef __AVX512F__
    typedef typename AFIELD1::real_t real_t;
    if (sizeof(real_t) != 4 || m_nin != 24)
        return;
    const int Nxc = m_block_index.coarse_lattice_size(0);
    const int Nyc = m_block_index.coarse_lattice_size(1);
    const int Nzc = m_block_index.coarse_lattice_size(2);
    const int Ntc = m_block_index.coarse_lattice_size(3);
    const int coarse_nvol = m_block_index.coarse_nvol();
    const int Nxf = m_block_index.fine_lattice_size(0);
    const int Nyf = m_block_index.fine_lattice_size(1);
    const int Nzf = m_block_index.fine_lattice_size(2);
    const int Ntf = m_block_index.fine_lattice_size(3);
    const int Bx = Nxf / Nxc, By = Nyf / Nyc, Bz = Nzf / Nzc, Bt = Ntf / Ntc;
    if ((Bx % VLENXS != 0) || (By % VLENYS != 0))
        return;
    const int Nxv = Nxf / VLENXS, Nyv = Nyf / VLENYS;
    const int Bxv = Bx / VLENXS, Byv = By / VLENYS;
    const int Bsites_v = Bxv * Byv * Bz * Bt;
    const int nhalf = Bsites_v * VLENXS * VLENYS * 6; // 256 * 6 = 1536 (divisible by 16!)
    if (nhalf % 16 != 0)
        return;
    const int num_vectors = static_cast<int>(m_testvectors.size());
    const size_t per_vec = static_cast<size_t>(nhalf) * 4; // sum_re, sum_im, diff_re, diff_im
    const size_t total = static_cast<size_t>(coarse_nvol) * num_vectors * per_vec;

#pragma omp master
    {
        if (m_tv_fp16_elems != total || !m_tv_fp16) {
            if (m_tv_fp16)
                std::free(m_tv_fp16);
            void *ptr = nullptr;
            if (posix_memalign(&ptr, 64, total * sizeof(uint16_t)) != 0 || !ptr)
                std::abort();
            m_tv_fp16 = static_cast<uint16_t *>(ptr);
            m_tv_fp16_elems = total;
        }
        m_tv_fp16_nvec = num_vectors;
        m_tv_fp16_nhalf = nhalf;
        m_tv_fp16_valid = false;
    }
#pragma omp barrier

    int ith, nth, ib_s, ib_e;
    set_threadtask(ith, nth, ib_s, ib_e, coarse_nvol);
    std::vector<float> tmp_sr(nhalf), tmp_si(nhalf), tmp_dr(nhalf), tmp_di(nhalf);

    for (int ib = ib_s; ib < ib_e; ++ib) {
        const int bx = ib % Nxc;
        const int byzt = ib / Nxc;
        const int by = byzt % Nyc;
        const int bzt = byzt / Nyc;
        const int bz = bzt % Nzc;
        const int bt = bzt / Nzc;
        const int ix0 = bx * Bxv, iy0 = by * Byv, iz0 = bz * Bz, it0 = bt * Bt;

        for (int ivec = 0; ivec < num_vectors; ++ivec) {
            const float *vp = reinterpret_cast<const float *>(
                const_cast<AFIELD2 &>(m_testvectors[ivec]).ptr(0));
            int p_idx = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = it0 + kt;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = iz0 + kz;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = iy0 + ky;
                        const size_t sbase = static_cast<size_t>(ix0) +
                                             static_cast<size_t>(Nxv) *
                                                 (iy + static_cast<size_t>(Nyv) *
                                                           (iz + static_cast<size_t>(Nzf) * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            const float *vs = vp + (sbase + kx) * (24 * VLENS);
                            for (int ic = 0; ic < 3; ++ic) {
                                for (int id = 0; id < 2; ++id) {
                                    const int o0r = (8 * ic + 2 * id) * VLENS;
                                    const int o0i = o0r + VLENS;
                                    const int o2r = (8 * ic + 2 * (id + 2)) * VLENS;
                                    const int o2i = o2r + VLENS;
                                    for (int k = 0; k < VLENS; ++k, ++p_idx) {
                                        tmp_sr[p_idx] = vs[o0r + k] + vs[o2r + k];
                                        tmp_si[p_idx] = vs[o0i + k] + vs[o2i + k];
                                        tmp_dr[p_idx] = vs[o0r + k] - vs[o2r + k];
                                        tmp_di[p_idx] = vs[o0i + k] - vs[o2i + k];
                                    }
                                }
                            }
                        }
                    }
                }
            }
            uint16_t *dst = m_tv_fp16 + (static_cast<size_t>(ib) * num_vectors + ivec) * per_vec;
            uint16_t *d_sr = dst;
            uint16_t *d_si = dst + nhalf;
            uint16_t *d_dr = dst + 2 * nhalf;
            uint16_t *d_di = dst + 3 * nhalf;
            for (int k = 0; k < nhalf; k += 16) {
                _mm256_store_si256(reinterpret_cast<__m256i *>(d_sr + k),
                                   _mm512_cvtps_ph(_mm512_loadu_ps(tmp_sr.data() + k), _MM_FROUND_TO_NEAREST_INT));
                _mm256_store_si256(reinterpret_cast<__m256i *>(d_si + k),
                                   _mm512_cvtps_ph(_mm512_loadu_ps(tmp_si.data() + k), _MM_FROUND_TO_NEAREST_INT));
                _mm256_store_si256(reinterpret_cast<__m256i *>(d_dr + k),
                                   _mm512_cvtps_ph(_mm512_loadu_ps(tmp_dr.data() + k), _MM_FROUND_TO_NEAREST_INT));
                _mm256_store_si256(reinterpret_cast<__m256i *>(d_di + k),
                                   _mm512_cvtps_ph(_mm512_loadu_ps(tmp_di.data() + k), _MM_FROUND_TO_NEAREST_INT));
            }
        }
    }
#pragma omp barrier
#pragma omp master
    { m_tv_fp16_valid = true; }
#pragma omp barrier
#endif
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::gramschmidt(std::vector<AFIELD2> &vectors) const {
    vout.detailed("%s: ::gramschmidt is called\n", class_name.c_str());

    gramschmidt_in_block_impl(vectors, m_afopr_fine, m_block_index, m_tmp1, m_tmp2,
                              &(m_real_array[0]), &(m_complex_array[0]));

    gramschmidt_in_block_impl(vectors, m_afopr_fine, m_block_index, m_tmp1, m_tmp2,
                              &(m_real_array[0]), &(m_complex_array[0]));
}

template <class AFIELD1, class AFIELD2>
void MultiGrid_Clover<AFIELD1, AFIELD2>::gramschmidt_double(std::vector<AFIELD2> &vectors) const {
    vout.crucial("%s: gramschmed_double is called\n", class_name.c_str());
    abort();
}
