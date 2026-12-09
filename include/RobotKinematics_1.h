#ifndef ROBOT_KINEMATICS_H
#define ROBOT_KINEMATICS_H
#include <iostream>
#include <cmath>
#include <immintrin.h>
#include <Eigen/Eigen>
#include <chrono>

class RobotKinematics_1 {
public:
    //EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    Eigen::VectorXd joint_vel_limit_;
    Eigen::VectorXd joint_pos_limit_;
    RobotKinematics_1() {};   //if you make it as a member in other class without passing any arguments, it is necessary.

    RobotKinematics_1 (
        Eigen::Matrix<double,6,4>& dh_matrix,
        bool input_dh_type,
        const Eigen::Vector<double,6>& input_pos,
        double input_time_step
    );
    RobotKinematics_1 (
        Eigen::Matrix<double,6,4>& dh_matrix,
        bool input_dh_type,
        const Eigen::Vector<double,6>& input_pos,
        Eigen::Matrix4d& input_T,
        double input_time_step
    );

    RobotKinematics_1 (
        Eigen::Matrix<double,6,4>& dh_matrix,
        bool input_dh_type,
        const Eigen::Vector<double ,6>& input_pos,
        Eigen::Matrix4d& input_initial_T,
        Eigen::Matrix4d& input_tool_T,
        double input_time_step
    );

    void SetJointPos (
        const Eigen::Vector<double ,6>& input_jpos
    );

    void initial_setting ();
    Eigen::MatrixXd set_W(std::vector<double>& weighted_vector);
    void set_Initial_T(Eigen::Matrix4d& T) {Initial_T_=T;}
    void set_joint_pos(Eigen::Vector<double ,6>& input) {joint_pos_= input;}
    Eigen::MatrixXd get_dhparameter ();
    int get_joint_number() {return joint_number_;}
    bool get_running_flag() {return running_flag_;}
    void calculate_T();

    Eigen::Matrix4d get_tool_T(){return robot_tool_T_;}
    Eigen::Matrix3d get_tool_R(){return robot_tool_R_;}
    Eigen::Vector3d get_tool_pos();
    Eigen::Vector3d get_tool_eul();
    Eigen::Quaterniond get_tool_qua();

    Eigen::Matrix3d get_flange_R(){return robot_flange_R_;}
    Eigen::Matrix4d get_flange_T(){return robot_flange_T_;}
    Eigen::Vector3d get_flange_pos();
    Eigen::Vector3d get_flange_eul();
    Eigen::Quaterniond get_flange_qua();

    Eigen::Matrix4d GetTft(){return Tool_T_;}

    Eigen::Matrix3d get_cur_tsf();
    Eigen::Matrix<double,6,6> GetDiagonalRotation();
    Eigen::Matrix<double,6,6> GetDiagonalRotationTranspose();
    Eigen::Vector<double,6> VelTrans(Eigen::Vector<double,6> vel_input);
    Eigen::Vector<double ,6> get_cur_jvel(){return joint_vel_;}
    //Eigen::Vector3d get_cur_pos(){ return cur_pos_;}
    //Eigen::Vector3d get_cur_eul(){ return euler_angle_;}

    Eigen::Vector<double ,6>  get_joint_pos(){return joint_pos_;}

    void AddTransformationMatrix(Eigen::Vector<double, 6> beta, Eigen::Vector<double, 6> b);
    Eigen::MatrixXd calculate_J();
    Eigen::Vector<double,6> calculate_q(Eigen::VectorXd& tar_vel);
    void safety_check();
    Eigen::Quaterniond eulerZYXToQuaternion(double yaw, double pitch, double roll);

    Eigen::Matrix<double,6,6> AdjointTransformation(const Eigen::Matrix3d& R, const Eigen::Vector3d& p);
    Eigen::Matrix<double,6,6> AdjointTransformation();
    Eigen::Matrix<double,6,6> wrenchTransformation(const Eigen::Matrix3d& R, const Eigen::Vector3d& p);
    Eigen::Vector3d QuaToAngVel(
        const Eigen::Quaterniond& q1,
        const Eigen::Quaterniond& q2,
        double dt
    );

private:

    Eigen::Vector<double ,6> joint_pos_;
    std::string yaml_path_;
    bool dh_type_;

    int joint_number_;
    bool running_flag_ = 1;
    bool vel_flag_ = 1;
    bool nan_flag_ = 1;
    double time_step_=0.015;

    Eigen::Vector<double,6> alpha_vector_, a_vector_, theta_vector_, d_vector_, alpha_vector_ra_, theta_vector_ra_;           //DH 参数向量
    Eigen::Vector3d z_vector_, z0_vector_, p_vector_, pe_vector_;                                                   //计算雅可比矩阵的中间向量
    Eigen::Vector3d tool_pos_, euler_angle_, flange_pos_, flange_eul_;
    Eigen::Vector<double,6> joint_vel_;
    Eigen::Quaterniond qua_, flange_qua_;

    Eigen::Matrix4d Initial_T_= Eigen::Matrix4d::Identity();
    Eigen::Matrix4d Tool_T_= Eigen::Matrix4d::Identity();
    std::vector<Eigen::Matrix4d> Vector_T_;                                                                      //动态矩阵序列 存储各个转换矩阵。
    std::vector<Eigen::Matrix4d> Vector_Ty_;

    Eigen::Matrix4d Robot_T_, T_middle_, T_accumulation_;                                                          //相关的转换矩阵
    Eigen::Matrix3d Robot_R_;

    Eigen::Matrix4d robot_flange_T_;
    Eigen::Matrix3d robot_flange_R_;

    Eigen::Matrix4d robot_tool_T_;
    Eigen::Matrix3d robot_tool_R_;

    Eigen::Matrix<double,6,6> Robot_R_Dia_ = Eigen::Matrix<double,6,6>::Identity();
    Eigen::Matrix<double,6,6> Robot_W_, Robot_J_, Robot_J_i_;
    Eigen::Matrix3d ang_tsf;
    Eigen::Vector<double, 6> beta_vector;
    Eigen::Vector<double, 6> yd_vector;
};

#endif