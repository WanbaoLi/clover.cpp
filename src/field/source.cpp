#include "field/source.h"

/*!
        @file    source_Local.cpp

        @brief   局部源向量的实现。

        @author  Hideo Matsufuru (matsufuru)


*/

const std::string Source_Local::class_name = "Source_Local";

void Source_Local::set_parameters(const Parameters &params) {
    std::string vlevel;
    if (!params.fetch_string("verbose_level", vlevel)) {
        m_vl = vout.set_verbose_level(vlevel);
    }

    //- 读取并检查输入参数
    std::vector<int> source_position;

    int err = 0;
    err += params.fetch_int_vector("source_position", source_position);

    if (err) {
        vout.crucial(m_vl, "Error at %s: input parameter not found.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    set_parameters(source_position);
}

void Source_Local::get_parameters(Parameters &params) const {
    params.set_int_vector("source_position", m_source_position);

    params.set_string("verbose_level", vout.get_verbose_level(m_vl));
}

void Source_Local::set_parameters(const std::vector<int> &source_position) {
    // ####  参数设置  ####
    int Ndim = CommonParameters::Ndim();

    std::vector<int> Lsize(Ndim);

    Lsize[0] = CommonParameters::Lx();
    Lsize[1] = CommonParameters::Ly();
    Lsize[2] = CommonParameters::Lz();
    Lsize[3] = CommonParameters::Lt();

    //- 打印输入参数
    vout.general(m_vl, "Source for spinor field - local:\n");
    for (int mu = 0; mu < Ndim; ++mu) {
        vout.general(m_vl, "  source_position[%d] = %d\n", mu, source_position[mu]);
    }

    //- 范围检查
    int err = 0;
    for (int mu = 0; mu < Ndim; ++mu) {
        // 注意：Lsize[mu] > abs(source_position[mu])
        err += ParameterCheck::non_negative(Lsize[mu] - abs(source_position[mu]));
    }

    if (err) {
        vout.crucial(m_vl, "Error at %s: parameter range check failed.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    assert(source_position.size() == Ndim);

    //- 保存数值
    m_source_position.resize(Ndim);
    m_source_position = source_position;

    for (int mu = 0; mu < Ndim; ++mu) {
        while (m_source_position[mu] < 0) {
            m_source_position[mu] += Lsize[mu];
        }
        m_source_position[mu] %= Lsize[mu];
    }

    //- 后处理
    std::vector<int> Nsize(Ndim);
    Nsize[0] = CommonParameters::Nx();
    Nsize[1] = CommonParameters::Ny();
    Nsize[2] = CommonParameters::Nz();
    Nsize[3] = CommonParameters::Nt();

    //- 检查源位置是否位于当前局域进程。
    m_in_node = true;
    for (int i = 0; i < Ndim; ++i) {
        int inode = m_source_position[i] / Nsize[i];

        if (inode != Communicator::ipe(i)) {
            m_in_node = false;
            break;
        }
    }

    //- 求源位置的局域坐标。
    if (m_in_node) {
        for (int i = 0; i < Ndim; ++i) {
            m_source_position[i] %= Nsize[i];
        }
    } else {
        for (int i = 0; i < Ndim; ++i) {
            m_source_position[i] = -1;
        }
    }
}

void Source_Local::set(Field &src, const int idx) {
    //- 清零场
    src.set(0.0); // src = 0.0

    if (m_in_node) {
        const int isite = m_index.site(m_source_position[0], m_source_position[1],
                                       m_source_position[2], m_source_position[3]);

        // XXX 复数按两个 double 存放
        src.set(2 * idx, isite, 0, 1.0);
    }
}

void Source_Local::set(Field &src, const int i_color, const int i_spin) {
    const int Nc = CommonParameters::Nc();
    const int idx = i_color + Nc * i_spin;

    set(src, idx);
}

void Source_Local::set_all_color(Field &src, const int i_spin) {
    const int Nc = CommonParameters::Nc();

    //- 清零场
    src.set(0.0);

    if (m_in_node) {
        const int isite = m_index.site(m_source_position[0], m_source_position[1],
                                       m_source_position[2], m_source_position[3]);

        for (int i_color = 0; i_color < Nc; ++i_color) {
            int idx = i_color + Nc * i_spin;
            int idx_r = 2 * idx;

            // XXX 复数按两个 double 存放
            src.set(idx_r, isite, 0, 1.0);
        }
    }
}

void Source_Local::set_all_color_spin(Field &src) {
    const int Nc = CommonParameters::Nc();
    const int Nd = CommonParameters::Nd();

    //- 清零场
    src.set(0.0);

    if (m_in_node) {
        const int isite = m_index.site(m_source_position[0], m_source_position[1],
                                       m_source_position[2], m_source_position[3]);

        for (int idx = 0; idx < Nc * Nd; ++idx) {
            int idx_r = 2 * idx;

            // XXX 复数按两个 double 存放
            src.set(idx_r, isite, 0, 1.0);
        }
    }
}

/*!
        @file    source_Wall.cpp

        @brief   壁源向量的实现。

        @author  Yusuke Namekawa (namekawa)


*/

const std::string Source_Wall::class_name = "Source_Wall";

void Source_Wall::set_parameters(const Parameters &params) {
    std::string vlevel;
    if (!params.fetch_string("verbose_level", vlevel)) {
        m_vl = vout.set_verbose_level(vlevel);
    }

    //- 读取并检查输入参数
    std::vector<int> source_position;

    int err = 0;
    err += params.fetch_int_vector("source_position", source_position);

    if (err) {
        vout.crucial(m_vl, "Error at %s: input parameter not found.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    set_parameters(source_position);
}

void Source_Wall::get_parameters(Parameters &params) const {
    params.set_int_vector("source_position", m_source_position);

    params.set_string("verbose_level", vout.get_verbose_level(m_vl));
}

void Source_Wall::set_parameters(const std::vector<int> &source_position) {
    // ####  参数设置  ####
    const int Ndim = CommonParameters::Ndim();

    //- 全局格点大小
    std::vector<int> Lsize(Ndim);

    Lsize[0] = CommonParameters::Lx();
    Lsize[1] = CommonParameters::Ly();
    Lsize[2] = CommonParameters::Lz();
    Lsize[3] = CommonParameters::Lt();

    //- 局域大小
    std::vector<int> Nsize(Ndim);
    Nsize[0] = CommonParameters::Nx();
    Nsize[1] = CommonParameters::Ny();
    Nsize[2] = CommonParameters::Nz();
    Nsize[3] = CommonParameters::Nt();

    const int t_dir = Ndim - 1;

    //- 打印输入参数
    vout.general(m_vl, "Source for spinor field - Wall smeared:\n");
    vout.general(m_vl, "  source_position[t] = %d\n", source_position[t_dir]);

    //- 范围检查
    int err = 0;
    // 注意：Lsize[t_dir] > abs(source_position[t_dir])
    err += ParameterCheck::non_negative(Lsize[t_dir] - abs(source_position[t_dir]));

    if (err) {
        vout.crucial(m_vl, "Error at %s: parameter range check failed.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    //- 保存数值
    m_source_position.resize(Ndim);
    for (int mu = 0; mu < Ndim; ++mu) {
        m_source_position[mu] = 0;
    }
    m_source_position[t_dir] = (source_position[t_dir] + Lsize[t_dir]) % Lsize[t_dir];

    //- 后处理

    //- t 方向上的 PE 位置。
    int tpe = m_source_position[t_dir] / Nsize[t_dir];

    m_in_node = false;

    if (tpe == Communicator::ipe(t_dir)) {
        m_in_node = true;
    }
}

void Source_Wall::set(Field &src, const int idx) {
    const int Ndim = CommonParameters::Ndim();

    //- 全局格点大小
    const int Lx = CommonParameters::Lx();
    const int Ly = CommonParameters::Ly();
    const int Lz = CommonParameters::Lz();

    const int Lvol3 = Lx * Ly * Lz;

    //- 局域大小
    std::vector<int> Nsize(Ndim);

    Nsize[0] = CommonParameters::Nx();
    Nsize[1] = CommonParameters::Ny();
    Nsize[2] = CommonParameters::Nz();
    Nsize[3] = CommonParameters::Nt();

    //- 清零场
    src.set(0.0);

    if (m_in_node) {
        int t = m_source_position[3] % Nsize[3];

        for (int z = 0; z < Nsize[2]; ++z) {
            for (int y = 0; y < Nsize[1]; ++y) {
                for (int x = 0; x < Nsize[0]; ++x) {
                    int isite = m_index.site(x, y, z, t);

                    // XXX 场布局：复数按两个 double 存放
                    src.set(2 * idx, isite, 0, 1.0 / Lvol3);
                }
            }
        }
    }
}

void Source_Wall::set(Field &src, const int i_color, const int i_spin) {
    const int Nc = CommonParameters::Nc();
    const int idx = i_color + Nc * i_spin;

    set(src, idx);
}

void Source_Wall::set_all_color(Field &src, const int i_spin) {
    const int Nc = CommonParameters::Nc();
    const int Ndim = CommonParameters::Ndim();

    //- 全局格点大小
    const int Lx = CommonParameters::Lx();
    const int Ly = CommonParameters::Ly();
    const int Lz = CommonParameters::Lz();

    const int Lvol3 = Lx * Ly * Lz;

    //- 局域大小
    std::vector<int> Nsize(Ndim);

    Nsize[0] = CommonParameters::Nx();
    Nsize[1] = CommonParameters::Ny();
    Nsize[2] = CommonParameters::Nz();
    Nsize[3] = CommonParameters::Nt();

    //- 清零场
    src.set(0.0);

    if (m_in_node) {
        int t = m_source_position[3] % Nsize[3];

        for (int z = 0; z < Nsize[2]; ++z) {
            for (int y = 0; y < Nsize[1]; ++y) {
                for (int x = 0; x < Nsize[0]; ++x) {
                    int isite = m_index.site(x, y, z, t);

                    for (int i_color = 0; i_color < Nc; ++i_color) {
                        int idx = i_color + Nc * i_spin;
                        int idx_r = 2 * idx;

                        // XXX 场布局：复数按两个 double 存放
                        src.set(idx_r, isite, 0, 1.0 / Lvol3);
                    }
                }
            }
        }
    }
}

void Source_Wall::set_all_color_spin(Field &src) {
    const int Nc = CommonParameters::Nc();
    const int Nd = CommonParameters::Nd();
    const int Ndim = CommonParameters::Ndim();

    //- 全局格点大小
    const int Lx = CommonParameters::Lx();
    const int Ly = CommonParameters::Ly();
    const int Lz = CommonParameters::Lz();

    const int Lvol3 = Lx * Ly * Lz;

    //- 局域大小
    std::vector<int> Nsize(Ndim);

    Nsize[0] = CommonParameters::Nx();
    Nsize[1] = CommonParameters::Ny();
    Nsize[2] = CommonParameters::Nz();
    Nsize[3] = CommonParameters::Nt();

    //- 清零场
    src.set(0.0);

    if (m_in_node) {
        int t = m_source_position[3] % Nsize[3];

        for (int z = 0; z < Nsize[2]; ++z) {
            for (int y = 0; y < Nsize[1]; ++y) {
                for (int x = 0; x < Nsize[0]; ++x) {
                    int isite = m_index.site(x, y, z, t);

                    for (int idx = 0; idx < Nc * Nd; ++idx) {
                        int idx_r = 2 * idx;

                        // XXX 场布局：复数按两个 double 存放
                        src.set(idx_r, isite, 0, 1.0 / Lvol3);
                    }
                }
            }
        }
    }
}
