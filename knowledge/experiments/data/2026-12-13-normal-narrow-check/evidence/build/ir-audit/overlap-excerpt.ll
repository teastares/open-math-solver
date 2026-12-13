; *** IR Dump Before InstrProfilingLoweringPass on [module] ***
; Function Attrs: mustprogress uwtable
define linkonce_odr dso_local noundef zeroext i1 @_ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb(ptr noundef nonnull align 16 dereferenceable(1072) %0, ptr noundef nonnull align 8 dereferenceable(48) %1, ptr noundef align 8 dead_on_return %2, ptr noundef nonnull align 16 dereferenceable(48) %3, i1 noundef zeroext %4) local_unnamed_addr #4 comdat align 2 personality ptr @__gxx_personality_seh0 {
  %6 = alloca [10 x i8], align 16
  %7 = alloca [10 x i8], align 16
  %8 = alloca [10 x i8], align 16
  %9 = alloca [10 x i8], align 16
  %10 = alloca %"class.std::__1::vector.9", align 8
  %11 = alloca %"class.Eigen::Matrix.35", align 8
  %12 = alloca %"class.Eigen::Matrix.35", align 8
  %13 = alloca %"class.Eigen::Matrix", align 8
  %14 = alloca %"class.std::__1::span.1", align 8
  %15 = alloca %"class.std::__1::span.1", align 8
  %16 = alloca %"class.std::__1::vector", align 8
  %17 = alloca %"class.Eigen::Matrix", align 8
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 5)
  %18 = getelementptr inbounds nuw i8, ptr %3, i64 32
  %19 = load ptr, ptr %18, align 16, !tbaa !98
  %20 = icmp eq ptr %19, null
  br i1 %20, label %26, label %21

21:                                               ; preds = %5
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 6)
  %22 = load ptr, ptr %19, align 8, !tbaa !101
  %23 = getelementptr inbounds nuw i8, ptr %22, i64 48
  %24 = load ptr, ptr %23, align 8
  %25 = ptrtoint ptr %24 to i64
  call void @llvm.instrprof.value.profile(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i64 %25, i32 0, i32 0)
  call void %24(ptr noundef nonnull align 8 dereferenceable(8) %19), !inline_history !332
  br label %26

26:                                               ; preds = %5, %21
  %27 = getelementptr inbounds nuw i8, ptr %0, i64 1048
  %28 = load i8, ptr %27, align 8, !tbaa !39, !range !116, !noundef !117
  %29 = trunc nuw i8 %28 to i1
  br i1 %29, label %30, label %1675

30:                                               ; preds = %26
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 8)
  %31 = getelementptr inbounds nuw i8, ptr %2, i64 8
  %32 = load i64, ptr %31, align 8, !tbaa !281
  %33 = getelementptr inbounds nuw i8, ptr %1, i64 8
  %34 = load i64, ptr %33, align 8, !tbaa !104
  %35 = icmp eq i64 %32, %34
  br i1 %35, label %36, label %1675

36:                                               ; preds = %30
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 10)
  %37 = getelementptr inbounds nuw i8, ptr %0, i64 112
  %38 = load i64, ptr %37, align 16, !tbaa !333
  %39 = icmp ult i64 %34, %38
  br i1 %39, label %1675, label %40

40:                                               ; preds = %36
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 13)
  %41 = getelementptr inbounds nuw i8, ptr %1, i64 16
  %42 = getelementptr inbounds nuw i8, ptr %1, i64 24
  %43 = load i64, ptr %42, align 8, !tbaa !278
  %44 = icmp ugt i64 %43, %34
  br i1 %44, label %1675, label %45

45:                                               ; preds = %40
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 19)
  %46 = getelementptr inbounds nuw i8, ptr %1, i64 32
  %47 = getelementptr inbounds nuw i8, ptr %1, i64 40
  %48 = load i64, ptr %47, align 8, !tbaa !104
  %49 = icmp eq i64 %48, 0
  br i1 %49, label %53, label %50

50:                                               ; preds = %45
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 21)
  %51 = load i64, ptr %0, align 16, !tbaa !274
  %52 = icmp eq i64 %48, %51
  br i1 %52, label %53, label %1675

53:                                               ; preds = %50, %45
  %54 = load i64, ptr %33, align 8, !tbaa !27
  %55 = load i64, ptr %31, align 8, !tbaa !27
  %56 = icmp eq i64 %54, 0
  %57 = icmp eq i64 %55, 0
  %58 = zext i1 %56 to i64
  call void @llvm.instrprof.increment.step(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 231, i64 %58)
  %59 = select i1 %56, i1 true, i1 %57
  br i1 %59, label %77, label %60

60:                                               ; preds = %53
  %61 = load ptr, ptr %2, align 8, !tbaa !37
  %62 = load ptr, ptr %1, align 8, !tbaa !37
  %63 = ptrtoint ptr %62 to i64
  %64 = ptrtoint ptr %61 to i64
  %65 = icmp ugt ptr %62, %61
  br i1 %65, label %70, label %66

66:                                               ; preds = %60
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 38)
  %67 = sub i64 %64, %63
  %68 = shl i64 %54, 3
  %69 = icmp ult i64 %67, %68
  br label %74

70:                                               ; preds = %60
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 39)
  %71 = sub i64 %63, %64
  %72 = shl i64 %55, 3
  %73 = icmp ult i64 %71, %72
  br label %74

74:                                               ; preds = %66, %70
  %75 = phi i1 [ %69, %66 ], [ %73, %70 ]
  br i1 %75, label %1675, label %76

76:                                               ; preds = %74
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 0)
  br label %77

77:                                               ; preds = %76, %53
  %78 = load i64, ptr %42, align 8, !tbaa !27
  %79 = load i64, ptr %31, align 8, !tbaa !27
  %80 = icmp eq i64 %78, 0
  %81 = icmp eq i64 %79, 0
  %82 = zext i1 %80 to i64
  call void @llvm.instrprof.increment.step(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 232, i64 %82)
  %83 = select i1 %80, i1 true, i1 %81
  br i1 %83, label %101, label %84

84:                                               ; preds = %77
  %85 = load ptr, ptr %2, align 8, !tbaa !37
  %86 = load ptr, ptr %41, align 8, !tbaa !226
  %87 = ptrtoint ptr %86 to i64
  %88 = ptrtoint ptr %85 to i64
  %89 = icmp ugt ptr %86, %85
  br i1 %89, label %94, label %90

90:                                               ; preds = %84
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 40)
  %91 = sub i64 %88, %87
  %92 = shl i64 %78, 4
  %93 = icmp ult i64 %91, %92
  br label %98

94:                                               ; preds = %84
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 41)
  %95 = sub i64 %87, %88
  %96 = shl i64 %79, 3
  %97 = icmp ult i64 %95, %96
  br label %98

98:                                               ; preds = %90, %94
  %99 = phi i1 [ %93, %90 ], [ %97, %94 ]
  br i1 %99, label %1675, label %100

100:                                              ; preds = %98
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 1)
  br label %101

101:                                              ; preds = %100, %77
  %102 = load i64, ptr %47, align 8, !tbaa !27
  %103 = load i64, ptr %31, align 8, !tbaa !27
  %104 = icmp eq i64 %102, 0
  %105 = icmp eq i64 %103, 0
  %106 = zext i1 %104 to i64
  call void @llvm.instrprof.increment.step(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 233, i64 %106)
  %107 = select i1 %104, i1 true, i1 %105
  br i1 %107, label %125, label %108

108:                                              ; preds = %101
  %109 = load ptr, ptr %2, align 8, !tbaa !37
  %110 = load ptr, ptr %46, align 8, !tbaa !37
  %111 = ptrtoint ptr %110 to i64
  %112 = ptrtoint ptr %109 to i64
  %113 = icmp ugt ptr %110, %109
  br i1 %113, label %118, label %114

114:                                              ; preds = %108
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 44)
  %115 = sub i64 %112, %111
  %116 = shl i64 %102, 3
  %117 = icmp ult i64 %115, %116
  br label %122

118:                                              ; preds = %108
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 45)
  %119 = sub i64 %111, %112
  %120 = shl i64 %103, 3
  %121 = icmp ult i64 %119, %120
  br label %122

122:                                              ; preds = %114, %118
  %123 = phi i1 [ %117, %114 ], [ %121, %118 ]
  br i1 %123, label %1675, label %124

124:                                              ; preds = %122
  call void @llvm.instrprof.increment(ptr @__profn__ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInputENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb, i64 996187044235684826, i32 267, i32 2)
  br label %125

