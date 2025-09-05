# eliminate newlines

if __name__ == "__main__":
    for n in range(3,32):
        with open(f"{n}.txt","r") as f:
            content = f.read()
            content = content.replace("\n","")
            content = content.replace("Size", "\nSize")
        with open(f"{n}.txt","w") as f:
            f.write(content)
