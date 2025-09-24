from math import *
import matplotlib.pyplot as plt
import numpy as np

class FuelCharge:
    def __init__(self, V, e_0, D, omega, rho_t ):
        self.D = D  # диаметр заряда
        self.e_0 = e_0  # начальная толщина
        self.V = V  # объем
        self.d = D - 2*e_0
        self.eps_f = 1 - self.d**2 / D**2
        self.l = V / (pi * self.eps_f * D**2 / 4)
        self.F_ks = pi * D**2 / 4 
        self.omega = omega
        self.rho_t = rho_t
        
    def S(self,e):
        return pi * (self.d + 2 * e) * self.l
    
    def F_kan(self,e):
        return pi

class SlotCharge(FuelCharge):
    def __init__(self, V, e_0, D, omega, rho_t, n, a, c):
        super().__init__(V, e_0, D, omega, rho_t)
        self.n = n 
        self.a = a
        self.c = c 
        
        #некоторые безразмерные константы:
        self.d_1 = self.d / self.D
        self.a_1 = self.a / self.l
        self.c_1 = self.c / self.D

    def S1(self,e):  
        S1 = pi * (self.d + 2 * e) * (self.l - self.a - e)
        return S1
    
    def beta(self, e):
        argument = (self.c + 2*e) / (self.d + 2*e)
        return asin(argument) 

    def end_condition_1(self):
        alpha = pi / self.n
        e1 = 0.5 * (self.d * sin(alpha) - self.c) / (1 - sin(alpha))
        return e1

    def S2(self, e):
        e1 = self.end_condition_1()
        if e > e1:
            return 0
        
        alpha = pi / self.n
        beta_val = self.beta(e)
        return self.n * (alpha - beta_val) * (self.d + 2*e) * self.a
    
    def b1(self, e):
        C1 = sqrt(self.D**2 - (self.c + 2*e)**2)
        C2 = sqrt((self.d + 2*e)**2 - (self.c + 2*e)**2)
        return 0.5 * (C1 - C2)

    def b2(self, e):
        alpha = pi / self.n
        C1 = sqrt(self.D**2 - (self.c + 2*e)**2)
        C2 = (self.c + 2*e) / tan(alpha)
        return 0.5 * (C1 - C2)

    def end_condition_2(self):
        alpha = pi / self.n
        e2 = self.D * sin(alpha) - self.c / 2
        return e2
    
    def S3(self,e):
        e1 = self.end_condition_1()
        e2 = self.end_condition_2()

        if e > e2:
            return 0
        elif e > e1:
            b_val = self.b2(e)
        else:
            b_val = self.b1(e)
        
        return 2 * self.n * self.a * b_val
    
    def S4(self,e):
        S4 = pi /4 * (self.D**2 - (self.d + 2 * e)**2)
        return S4

    def S_sum(self,e):
        S_sum = self.S1(e) + self.S2(e) + self.S3(e) + self.S4(e) 
        return S_sum
    
    def S_middle(self,e):
        S_middle = (self.S1(e) + self.S2(e) + self.S3(e) + self.S4(e)) / 4
        return S_middle

# Пример использования с построением графика
if __name__ == "__main__":
    # Исходные данные
    D = 240  # мм
    omega = 100  # кг
    rho_t = 1750  # кг/м³
    
    # Переводим единицы измерения
    rho_t_mm = rho_t * 1e-9  # кг/мм³
    V = omega / rho_t_mm  # мм³
    
    # Параметры заряда
    e_0 = 90  # мм
    n = 4
    a = 450  # мм
    c = 10  # мм

    # Создаем объект заряда
    charge = SlotCharge(V, e_0, D, omega, rho_t, n, a, c)
    
    # Создаем массив значений e от 0 до e_0
    e_values = np.linspace(0, e_0, 1000)
    
    # Вычисляем площади для каждого e
    S1_values = []
    S2_values = []
    S3_values = []
    S4_values = []
    S_sum_values = []
    S_middle_values = []
    
    for e in e_values:
        S1_values.append(charge.S1(e) / 1e6)  # Переводим в м²
        S2_values.append(charge.S2(e) / 1e6)
        S3_values.append(charge.S3(e) / 1e6)
        S4_values.append(charge.S4(e) / 1e6)
        S_sum_values.append(charge.S_sum(e) / 1e6)
        S_middle_values.append(charge.S_middle(e) / 1e6)
    
    # Построение графика
    plt.figure(figsize=(12, 8))
    
    # Основной график - суммарная площадь
    plt.plot(e_values, S_sum_values, 'b-', linewidth=2, label='Суммарная площадь горения, $S_{Σ}(e)$')
    plt.plot(e_values, S_middle_values, 'r--', linewidth=2, label='Средняя площадь горения, $S_{ср}(e)$')
    
    # Отдельные компоненты площади
    plt.plot(e_values, S1_values, 'g-', alpha=0.7, label='$S_1(e)$')
    plt.plot(e_values, S2_values, 'm-', alpha=0.7, label='$S_2(e)$')
    plt.plot(e_values, S3_values, 'c-', alpha=0.7, label='$S_3(e)$')
    plt.plot(e_values, S4_values, 'y-', alpha=0.7, label='$S_4(e)$')
    
    # Настройки графика
    plt.xlabel('Толщина сгоревшего свода, e (мм)', fontsize=12)
    plt.ylabel('Площадь поверхности горения (м²)', fontsize=12)
    plt.title('Зависимость площади поверхности горения щелевого заряда от толщины сгоревшего свода', fontsize=14)
    plt.grid(True, alpha=0.3)
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    
    # Добавляем вертикальную линию для e_0
    plt.axvline(x=e_0, color='r', linestyle=':', alpha=0.7, label=f'Максимальная толщина свода (e₀ = {e_0} мм)')
    
    plt.tight_layout()
    plt.show()
    
    # Вывод численных значений
    print("=" * 80)
    print("АНАЛИЗ ЗАВИСИМОСТИ ПЛОЩАДИ ПОВЕРХНОСТИ ГОРЕНИЯ ОТ ТОЛЩИНЫ СГОРЕВШЕГО СВОДА")
    print("=" * 80)
    print(f"Параметры заряда: D={D} мм, e₀={e_0} мм, n={n}, a={a} мм, c={c} мм")
    print(f"Длина заряда: {charge.l:.1f} мм")
    print(f"Внутренний диаметр: {charge.d:.1f} мм")
    print()
    
    # Значения площадей при e = 0
    print("Начальные значения (e = 0 мм):")
    print(f"S1(0) = {S1_values[0]:.4f} м²")
    print(f"S2(0) = {S2_values[0]:.4f} м²") 
    print(f"S3(0) = {S3_values[0]:.4f} м²")
    print(f"S4(0) = {S4_values[0]:.4f} м²")
    print(f"S_Σ(0) = {S_sum_values[0]:.4f} м²")
    print(f"S_ср(0) = {S_middle_values[0]:.4f} м²")
    print()
    
    # Значения площадей при e = e_0
    print(f"Конечные значения (e = {e_0} мм):")
    print(f"S1({e_0}) = {S1_values[-1]:.4f} м²")
    print(f"S2({e_0}) = {S2_values[-1]:.4f} м²")
    print(f"S3({e_0}) = {S3_values[-1]:.4f} м²")
    print(f"S4({e_0}) = {S4_values[-1]:.4f} м²")
    print(f"S_Σ({e_0}) = {S_sum_values[-1]:.4f} м²")
    print(f"S_ср({e_0}) = {S_middle_values[-1]:.4f} м²")
    print()
    
    # Анализ характеристик горения
    print("\nХАРАКТЕРИСТИКИ ГОРЕНИЯ:")
    max_S_sum = max(S_sum_values)
    max_S_middle = max(S_middle_values)
    e_max_S = e_values[S_sum_values.index(max_S_sum)]
    
    print(f"Максимальная суммарная площадь: {max_S_sum:.4f} м² при e = {e_max_S:.1f} мм")
    print(f"Максимальная средняя площадь: {max_S_middle:.4f} м²")
    print(f"Отношение максимальной/начальной площади: {max_S_sum/S_sum_values[0]:.2f}")