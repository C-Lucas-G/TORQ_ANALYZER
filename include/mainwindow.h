#pragma once

#include <QMainWindow>
#include <memory>

class MainWindow final : public QMainWindow {
public:
    explicit MainWindow(QWidget *parent = nullptr);
    ~MainWindow() override;

private:
    struct Impl;
    std::unique_ptr<Impl> d;
};