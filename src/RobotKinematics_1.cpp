#include "RobotKinematics_1.h"

RobotKinematics_1::RobotKinematics_1 (
    Eigen::Matrix<double,6,4>& dh_matrix,
    bool input_dh_type,
    const Eigen::Vector<double ,6>& input_pos,
    double input_time_step):dh_type_(input_dh_type), joint_pos_(input_pos),time_step_(input_time_step){                                                      //构造函数的重构，手动设定DH参数
    joint_number_=dh_matrix.rows();
    alpha_vector_= dh_matrix.col(0);
    a_vector_= dh_matrix.col(1);
    theta_vector_= dh_matrix.col(2);
    d_vector_= dh_matrix.col(3);
    initial_setting();
    calculate_T();
};

RobotKinematics_1::RobotKinematics_1 (
    Eigen::Matrix<double,6,4>& dh_matrix,
    bool input_dh_type,
    const Eigen::Vector<double ,6>& input_pos,
    Eigen::Matrix4d& input_T,
    double input_time_step):dh_type_(input_dh_type), joint_pos_(input_pos),time_step_(input_time_step),Initial_T_(input_T){                                                      //构造函数的重构，手动设定DH参数
    joint_number_=dh_matrix.rows();
    alpha_vector_= dh_matrix.col(0);
    a_vector_= dh_matrix.col(1);
    theta_vector_= dh_matrix.col(2);
    d_vector_= dh_matrix.col(3);
    initial_setting();
    calculate_T();
};

RobotKinematics_1::RobotKinematics_1 (
    Eigen::Matrix<double,6,4>& dh_matrix,
    bool input_dh_type,
    const Eigen::Vector<double ,6>& input_pos,
    Eigen::Matrix4d& input_initial_T,
    Eigen::Matrix4d& input_tool_T,
    double input_time_step):dh_type_(input_dh_type), joint_pos_(input_pos),time_step_(input_time_step),Initial_T_(input_initial_T),Tool_T_(input_tool_T){                                                      //构造函数的重构，手动设定DH参数
    joint_number_=dh_matrix.rows();
    alpha_vector_= dh_matrix.col(0);
    a_vector_= dh_matrix.col(1);
    theta_vector_= dh_matrix.col(2);
    d_vector_= dh_matrix.col(3);
    initial_setting();
    beta_vector << 0,0,0,0,0,0;
    yd_vector   << 0,0,0,0,0,0;
    AddTransformationMatrix(beta_vector, yd_vector);
    calculate_T();
};

void RobotKinematics_1::initial_setting(){
    Vector_T_.resize(joint_number_);
    Vector_Ty_.resize(joint_number_);
    alpha_vector_ra_.resize(joint_number_);
    theta_vector_ra_.resize(joint_number_);
    Robot_J_.resize(6, joint_number_);
    Robot_W_.resize(joint_number_,joint_number_);
    Robot_W_.setIdentity();
    joint_vel_limit_.resize(joint_number_);
    joint_vel_limit_.setConstant(1000);
    joint_vel_.resize(joint_number_);
    joint_pos_limit_.resize(joint_number_);
};

void RobotKinematics_1::SetJointPos (
    const Eigen::Vector<double ,6>& input_jpos){                                                      //构造函数的重构，手动设定DH参数
    joint_pos_ = input_jpos;
    calculate_T();
};

Eigen::MatrixXd RobotKinematics_1::get_dhparameter(){                                                 //把DH参数输出为一个矩阵表示

    Eigen::MatrixXd DH_Parameter(joint_number_, 4);
    DH_Parameter.col(0) = alpha_vector_;
    DH_Parameter.col(1) = a_vector_;
    DH_Parameter.col(2) = theta_vector_;
    DH_Parameter.col(3) = d_vector_;
    return DH_Parameter;
}

Eigen::MatrixXd RobotKinematics_1::set_W(std::vector<double>& weighted_elements){

    Robot_W_.setIdentity();
    if (weighted_elements.size()!=joint_number_){
        std::cerr << "Error: the number of weighted elements does not match the joint number!!!" << std::endl;
        running_flag_= false;
        return Robot_W_;
    }
    for (int i = 0; i < joint_number_; i++) {
        Robot_W_(i, i) = weighted_elements[i];
    }
    return Robot_W_;
}


void RobotKinematics_1::AddTransformationMatrix(Eigen::Vector<double, 6> beta, Eigen::Vector<double, 6> b)
{
    Eigen::Matrix4d Ty = Eigen::Matrix4d::Identity(); // 初始化单位矩阵
    for (int i = 0; i < joint_number_; ++i){
        Ty(0, 0) = cos(beta[i]);
        Ty(0, 2) = sin(beta[i]);
        Ty(2, 0) = -sin(beta[i]);
        Ty(2, 2) = cos(beta[i]);
        Ty(1, 3) = b[i];
        Vector_Ty_[i] = Ty;
    }
}

void RobotKinematics_1::calculate_T(){                                                     //正向运动学，计算转换矩阵
    Robot_T_.setIdentity();
    alpha_vector_ra_=alpha_vector_/180*M_PI;
    theta_vector_ra_=theta_vector_/180*M_PI+joint_pos_;                                                                  //角度转弧度,并更新转角

    for (int i = 0; i < joint_number_; ++i){
        if (dh_type_==1){
        T_middle_ << cos(theta_vector_ra_[i]), -sin(theta_vector_ra_[i]), 0, a_vector_[i],
                    sin(theta_vector_ra_[i]) * cos(alpha_vector_ra_[i]), cos(theta_vector_ra_[i]) * cos(alpha_vector_ra_[i]), -sin(alpha_vector_ra_[i]), -d_vector_[i] * sin(alpha_vector_ra_[i]),
                    sin(theta_vector_ra_[i]) * sin(alpha_vector_ra_[i]), cos(theta_vector_ra_[i]) * sin(alpha_vector_ra_[i]),  cos(alpha_vector_ra_[i]),  d_vector_[i] * cos(alpha_vector_ra_[i]),
                    0, 0, 0, 1;
        T_middle_ = T_middle_*Vector_Ty_[i];
        }
        else{
        T_middle_ << cos(theta_vector_ra_[i]), -sin(theta_vector_ra_[i]) * cos(alpha_vector_ra_[i]), sin(theta_vector_ra_[i]) * sin(alpha_vector_ra_[i]), a_vector_[i] * cos(theta_vector_ra_[i]),
                     sin(theta_vector_ra_[i]), cos(theta_vector_ra_[i]) * cos(alpha_vector_ra_[i]), -cos(theta_vector_ra_[i]) * sin(alpha_vector_ra_[i]), a_vector_[i] * sin(theta_vector_ra_[i]),
                    0, sin(alpha_vector_ra_[i]), cos(alpha_vector_ra_[i]), d_vector_[i],
                    0, 0, 0, 1;
        T_middle_ = T_middle_*Vector_Ty_[i];
        }
        Vector_T_[i]=T_middle_;
        Robot_T_ *= T_middle_;
    }
    Robot_R_ = Robot_T_.topLeftCorner<3, 3>();

    robot_tool_T_ = Initial_T_*Robot_T_*Tool_T_;
    robot_tool_R_ = robot_tool_T_.topLeftCorner<3, 3>();

    robot_flange_T_ = Initial_T_*Robot_T_;
    robot_flange_R_ = robot_flange_T_.topLeftCorner<3, 3>();
}

Eigen::Vector3d RobotKinematics_1::get_tool_pos(){
    tool_pos_=robot_tool_T_.col(3).head(3);
    return tool_pos_;
}

Eigen::Vector3d RobotKinematics_1::get_tool_eul(){
    //euler_angle_=Robot_R_.eulerAngles(2,1,0);
    //make sure pitch angle is within [-pi/2, pi/2].

    euler_angle_(1) = std::atan2(-robot_tool_T_(2, 0), std::sqrt(robot_tool_T_(2, 1) * robot_tool_T_(2, 1) + robot_tool_T_(2, 2) * robot_tool_T_(2, 2)));
    if (std::abs(std::cos(euler_angle_(1))) < 1e-6) {
        euler_angle_(0) = std::atan2(-robot_tool_T_(0, 1), robot_tool_T_(1, 1));
        euler_angle_(2) = 0.0;
    } else {
        euler_angle_(0) = std::atan2(robot_tool_T_(1, 0), robot_tool_T_(0, 0));
        euler_angle_(2) = std::atan2(robot_tool_T_(2, 1), robot_tool_T_(2, 2));
    }
    //Rz*Ry*Rx  0是Z角  1是Y角  2是X角
    return euler_angle_;
}

Eigen::Quaterniond RobotKinematics_1::get_tool_qua(){
    qua_= Eigen::Quaterniond(robot_tool_T_.topLeftCorner<3, 3>());
    qua_.normalize();
    return qua_;
}


Eigen::Vector3d RobotKinematics_1::get_flange_pos(){
    flange_pos_=robot_flange_T_.col(3).head(3);
    return flange_pos_;
}

Eigen::Vector3d RobotKinematics_1::get_flange_eul(){
    //euler_angle_=Robot_R_.eulerAngles(2,1,0);
    //make sure pitch angle is within [-pi/2, pi/2].

    flange_eul_(1) = std::atan2(-robot_flange_T_(2, 0), std::sqrt(robot_flange_T_(2, 1) * robot_flange_T_(2, 1) + robot_flange_T_(2, 2) * robot_flange_T_(2, 2)));
    if (std::abs(std::cos(flange_eul_(1))) < 1e-6) {
        flange_eul_(0) = std::atan2(-robot_flange_T_(0, 1), robot_flange_T_(1, 1));
        flange_eul_(2) = 0.0;
    } else {
        flange_eul_(0) = std::atan2(robot_flange_T_(1, 0), robot_flange_T_(0, 0));
        flange_eul_(2) = std::atan2(robot_flange_T_(2, 1), robot_flange_T_(2, 2));
    }
    //Rz*Ry*Rx  0是Z角  1是Y角  2是X角
    return flange_eul_;
}

Eigen::Quaterniond RobotKinematics_1::get_flange_qua(){
    flange_qua_= Eigen::Quaterniond(robot_flange_T_.topLeftCorner<3, 3>());
    flange_qua_.normalize();
    return flange_qua_;
}


// Eigen::Vector3d RobotKinematics_1::get_cur_eul(){
//     euler_angle_(1) = std::asin(Robot_T_(0, 2));
//     double cos_theta = std::cos(euler_angle_(1));
//     if (std::abs(cos_theta) > 1e-6) {
//         euler_angle_(0) = std::atan2(-Robot_T_(1, 2), Robot_T_(2, 2));
//         euler_angle_(2) = std::atan2(-Robot_T_(0, 1), Robot_T_(0, 0));
//     } else {
//         euler_angle_(0) = 0;
//         euler_angle_(2) = std::atan2(Robot_T_(1,0), Robot_T_(1,1));
//     }
//     return euler_angle_;                                               //Rx*Ry*Rz  0是X角  1是Y角  2是Z角
// }



Eigen::Vector<double,6> RobotKinematics_1::VelTrans(Eigen::Vector<double,6> vel_input){
    Eigen::Vector<double,6> vel;
    vel.head(3) = Robot_T_.topLeftCorner<3, 3>()*vel_input.head(3);
    vel.tail(3) = Robot_T_.topLeftCorner<3, 3>()*vel_input.tail(3);
    return vel;
}

Eigen::Matrix3d RobotKinematics_1::get_cur_tsf(){
    get_tool_eul();
    ang_tsf<< cos(euler_angle_(1))*cos(euler_angle_(0)), -sin(euler_angle_(0)),    0,
              cos(euler_angle_(1))*sin(euler_angle_(0)),  cos(euler_angle_(0)),    0,
             -sin(euler_angle_(1)),                       0,                       1;
    return ang_tsf;
}



Eigen::Matrix<double,6,6> RobotKinematics_1::GetDiagonalRotation(){
    Robot_R_Dia_.setIdentity();
    Robot_R_Dia_.block<3, 3>(0, 0) = robot_tool_R_;
    Robot_R_Dia_.block<3, 3>(3, 3) = robot_tool_R_;
    return Robot_R_Dia_;
}


Eigen::Matrix<double,6,6> RobotKinematics_1::GetDiagonalRotationTranspose(){
    Robot_R_Dia_.setIdentity();
    Robot_R_Dia_.block<3, 3>(0, 0) = robot_tool_R_.transpose();
    Robot_R_Dia_.block<3, 3>(3, 3) = robot_tool_R_.transpose();
    return Robot_R_Dia_;
}

Eigen::MatrixXd RobotKinematics_1::calculate_J(){                                                     //计算雅各比矩阵
    calculate_T();
    T_accumulation_.setIdentity();
    Robot_J_.setIdentity();

    pe_vector_=Robot_T_.col(3).head(3);
    if (dh_type_==1){
        for (int i = 0; i < joint_number_; ++i){
        T_accumulation_*=Vector_T_[i];
        p_vector_=pe_vector_-T_accumulation_.col(3).head(3);
        z_vector_=T_accumulation_.col(2).head(3);
        Robot_J_.col(i).head(3)=z_vector_.cross(p_vector_);
        Robot_J_.col(i).tail(3)=z_vector_;
        }
    }
    else{
        z0_vector_ << 0,0,1;
        pe_vector_=Robot_T_.col(3).head(3);
        Robot_J_.col(0).head(3)=z0_vector_.cross(pe_vector_);
        Robot_J_.col(0).tail(3)=z0_vector_;

        for (int i = 0; i < joint_number_-1; i++){
            T_accumulation_*=Vector_T_[i];
            p_vector_=pe_vector_-T_accumulation_.col(3).head(3);
            z_vector_=T_accumulation_.col(2).head(3);
            Robot_J_.col(i+1).head(3)=z_vector_.cross(p_vector_);
            Robot_J_.col(i+1).tail(3)=z_vector_;
        }
    }
    return Robot_J_;
}

Eigen::Vector<double,6> RobotKinematics_1::calculate_q(Eigen::VectorXd& tar_vel){                             //计算角度
    calculate_J();
    Eigen::Matrix<double, 6, 6> identity_matrix = Eigen::Matrix<double, 6, 6>::Identity();
    double lamda = 0.01;

    //Robot_J_i_=Robot_W_.inverse()*Robot_J_.transpose()*((Robot_J_*Robot_W_.inverse()*Robot_J_.transpose()).inverse());

    //std::chrono::time_point<std::chrono::high_resolution_clock> now= std::chrono::high_resolution_clock::now();
    Robot_J_i_=Robot_J_.transpose()*((Robot_J_*Robot_J_.transpose()).inverse());
    joint_vel_=Robot_J_i_*tar_vel;
    //std::cout<<"initial joint vel"<<joint_vel_.transpose() << std::endl;

    safety_check();

    // while (!vel_flag_)
    // {
    //     std::cout << "damping..."  << lamda <<std::endl;
    //     Robot_J_i_=Robot_J_.transpose()*((Robot_J_*Robot_J_.transpose()+lamda*lamda*identity_matrix).inverse());
    //     joint_vel_=Robot_J_i_*tar_vel;
    //     safety_check();
    //     lamda = lamda + 0.1;
    // }

    if (running_flag_)
    {
        //std::cout<<"final joint vel"<<joint_vel_.transpose() << std::endl;
        joint_pos_=joint_pos_+joint_vel_*time_step_;
    }
    return joint_pos_;
}

void RobotKinematics_1::safety_check(){
    running_flag_  = true;
    vel_flag_ = true;
    for (int i = 0; i < joint_number_; ++i){
        if (std::isnan(joint_pos_(i))){
            running_flag_  = false;
            std::cout << "Caution!!! NAN!!!" << std::endl;
            return;
            }

        if (abs(joint_vel_(i))>abs(joint_vel_limit_(i))){
            running_flag_ = false;
            vel_flag_ = false;
            std::cout << "Caution!!!" << std::endl;
            std::cout << "joint vel is too big!!!" << std::endl;
            std::cout<<joint_vel_.transpose()<<std::endl;
            return;
        }

        // if (abs(joint_pos_(i))>abs(joint_pos_limit_(i))){
        //     running_flag_ = false;
        //     std::cout << "Caution!!!" << std::endl;
        //     std::cout << "joint pos exceed the limit!!!" << std::endl;
        //     std::cout<<joint_pos_.transpose()<<std::endl;
        //     return;adjointTransformation
        // }
    }
    }

Eigen::Matrix<double,6,6> RobotKinematics_1::AdjointTransformation(const Eigen::Matrix3d& R, const Eigen::Vector3d& p)
{


    Eigen::Matrix3d p_hat;
    p_hat <<     0, -p.z(),  p.y(),
                p.z(),     0, -p.x(),
                -p.y(),  p.x(),     0;

    Eigen::Matrix<double,6,6> Adg;
    Adg.setZero();
    Adg.topLeftCorner<3,3>() = R;
    Adg.topRightCorner<3,3>() = p_hat * R;
    Adg.bottomLeftCorner<3,3>().setZero();
    Adg.bottomRightCorner<3,3>() = R;
    return Adg;
}


Eigen::Matrix<double,6,6> RobotKinematics_1::AdjointTransformation()
{
    Eigen::Vector3d p;
    Eigen::Matrix3d R;
    Eigen::Matrix3d p_hat;
    Eigen::Matrix<double,6,6> Adg;
    Adg.setZero();

    p = Tool_T_.topRightCorner<3,1>();
    R = Tool_T_.topLeftCorner<3,3>();
    p_hat <<     0,    -p.z(),   p.y(),
                p.z(),   0,     -p.x(),
               -p.y(),  p.x(),     0;

    Adg.topLeftCorner<3,3>() = R;
    Adg.topRightCorner<3,3>() = p_hat * R;
    Adg.bottomLeftCorner<3,3>().setZero();
    Adg.bottomRightCorner<3,3>() = R;
    return Adg;
}


Eigen::Matrix<double,6,6> RobotKinematics_1::wrenchTransformation(const Eigen::Matrix3d& R, const Eigen::Vector3d& p)
{
    Eigen::Matrix3d p_hat;
    p_hat <<     0, -p.z(),  p.y(),
                p.z(),     0, -p.x(),
                -p.y(),  p.x(),     0;

    Eigen::Matrix<double,6,6> Adjg_inv_T;
    Adjg_inv_T.setZero();
    Adjg_inv_T.topLeftCorner<3,3>() = R;
    Adjg_inv_T.topRightCorner<3,3>() = -p_hat * R;
    Adjg_inv_T.bottomLeftCorner<3,3>().setZero();
    Adjg_inv_T.bottomRightCorner<3,3>() = R;

    return Adjg_inv_T;
}

Eigen::Quaterniond RobotKinematics_1::eulerZYXToQuaternion(double yaw, double pitch, double roll) {
    Eigen::Matrix3d R;
    R = Eigen::AngleAxisd(yaw,   Eigen::Vector3d::UnitZ()) *
        Eigen::AngleAxisd(pitch, Eigen::Vector3d::UnitY()) *
        Eigen::AngleAxisd(roll,  Eigen::Vector3d::UnitX());
    return Eigen::Quaterniond(R);
}


Eigen::Vector3d RobotKinematics_1::QuaToAngVel(const Eigen::Quaterniond& q1, const Eigen::Quaterniond& q2, double dt) {
    Eigen::Quaterniond q1_norm = q1.normalized();
    Eigen::Quaterniond q2_norm = q2.normalized();
    if (q1_norm.dot(q2_norm) < 0.0) {
        q2_norm.coeffs() *= -1.0;
    }
    Eigen::Quaterniond q_rel = q1_norm.conjugate() * q2_norm;
    double w = std::clamp(q_rel.w(), -1.0, 1.0);
    double theta = 2.0 * std::acos(w);
    double sin_half_theta = std::sqrt(1.0 - w * w);
    Eigen::Vector3d axis;
    if (sin_half_theta < 1e-8) {
        axis = Eigen::Vector3d::Zero();
    } else {
        axis = q_rel.vec() / sin_half_theta;
    }
    return (theta / dt) * axis;
}

