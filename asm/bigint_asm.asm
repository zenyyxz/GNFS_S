section .text
    global bigint_add_asm
    global bigint_sub_asm
    global bigint_mul_asm

; limb_t bigint_add_asm(limb_t* res, const limb_t* a, size_t a_len, const limb_t* b, size_t b_len)
; RDI = res, RSI = a, RDX = a_len, RCX = b, R8 = b_len
bigint_add_asm:
    push rbp
    mov rbp, rsp
    push rbx

    xor r9, r9   ; index i
    mov r11, r8  ; counter for common part
    clc

    test r11, r11
    jz .skip_common

.loop_common:
    mov r10, [rsi + r9*8]
    adc r10, [rcx + r9*8]
    mov [rdi + r9*8], r10
    
    inc r9
    dec r11
    jnz .loop_common

.skip_common:
    setc r10b ; save carry flag

    mov r11, rdx
    sub r11, r9 ; remaining a limbs
    jz .done_no_a

    add r10b, 0xff ; restore carry flag

.loop_a_only_inner:
    mov r10, [rsi + r9*8]
    adc r10, 0
    mov [rdi + r9*8], r10
    
    inc r9
    dec r11
    jnz .loop_a_only_inner
    
    setc r10b ; save final carry

.done_no_a:
    movzx rax, r10b
    pop rbx
    pop rbp
    ret

; limb_t bigint_sub_asm(limb_t* res, const limb_t* a, size_t a_len, const limb_t* b, size_t b_len)
bigint_sub_asm:
    push rbp
    mov rbp, rsp
    push rbx

    xor r9, r9
    mov r11, r8
    clc

    test r11, r11
    jz .skip_common_sub

.loop_common_sub:
    mov r10, [rsi + r9*8]
    sbb r10, [rcx + r9*8]
    mov [rdi + r9*8], r10
    
    inc r9
    dec r11
    jnz .loop_common_sub

.skip_common_sub:
    setb r10b

    mov r11, rdx
    sub r11, r9
    jz .done_no_a_sub

    add r10b, 0xff ; restore borrow flag

.loop_a_only_inner_sub:
    mov r10, [rsi + r9*8]
    sbb r10, 0
    mov [rdi + r9*8], r10
    
    inc r9
    dec r11
    jnz .loop_a_only_inner_sub
    
    setb r10b

.done_no_a_sub:
    movzx rax, r10b
    pop rbx
    pop rbp
    ret

; void bigint_mul_asm(limb_t* res, const limb_t* a, size_t a_len, const limb_t* b, size_t b_len)
bigint_mul_asm:
    push rbp
    mov rbp, rsp
    push rbx
    push r12
    push r13
    push r14
    push r15
    push rdi ; [rsp+32] res
    push rsi ; [rsp+24] a
    push rdx ; [rsp+16] a_len
    push rcx ; [rsp+8] b
    push r8  ; [rsp] b_len

    xor r12, r12 ; j index for b

.loop_b:
    mov r8, [rsp] ; b_len
    cmp r12, r8
    je .done_mul

    mov rcx, [rsp+8] ; b
    mov r13, [rcx + r12*8] ; r13 = b[j]
    test r13, r13
    jz .skip_b_limb

    xor r14, r14 ; i index for a
    xor r15, r15 ; carry

.loop_a:
    mov rsi, [rsp+24] ; a
    mov rax, [rsi + r14*8] ; rax = a[i]
    mul r13                ; rdx:rax = a[i] * b[j]
    
    mov r11, r12
    add r11, r14
    
    mov rdi, [rsp+32] ; res
    add rax, r15           ; rax += carry
    adc rdx, 0             ; rdx += carry_from_add
    
    add [rdi + r11*8], rax
    adc rdx, 0             ; rdx += carry_from_add_to_res
    
    mov r15, rdx           ; carry = rdx

    inc r14
    mov rdx, [rsp+16] ; a_len
    cmp r14, rdx
    jne .loop_a

.done_a:
    mov rdi, [rsp+32] ; res
    mov r11, r12
    add r11, r14 ; r11 = j + a_len
    add [rdi + r11*8], r15

.skip_b_limb:
    inc r12
    jmp .loop_b

.done_mul:
    add rsp, 40 ; clean up stack
    pop r15
    pop r14
    pop r13
    pop r12
    pop rbx
    pop rbp
    ret
